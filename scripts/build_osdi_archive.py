#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
r"""Package precompiled OSDI libraries offline.

Stage bsim3v3.osdi, bsim4_ecl.osdi, psp103.osdi, LICENSE and NOTICE in one
directory. LICENSE collects the model terms (including the BSIM3v3 license).
NOTICE records the exact upstream builds, attributions and Si2 CMC notice.

    python3 scripts/build_osdi_archive.py --input-dir staged --output-dir dist \
        --version v0.39.0 --target linux-x86_64 --verify-reproducible
    python3 scripts/build_osdi_archive.py --check-bundle dist/*.tar.gz

The verifier checks the contents without extracting or loading native code.
Compare the archive SHA-256 with a trusted release digest before using it.
"""

import argparse
import gzip
import hashlib
import io
import json
import mmap
from pathlib import Path
import re
import shutil
import sys
import tarfile
import tempfile
import zlib

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "crates/zams-cli/pdk"))
from osdi_exports import require_batch


SCHEMA = "zams.osdi-bundle/1"
SOURCE_DATE_EPOCH = 0
# LicenseRef identifiers refer to the corresponding terms in the staged LICENSE.
PAYLOAD = {
    "LICENSE": ("LicenseRef-Bundle", "Zams OSDI bundle"),
    "NOTICE": ("LicenseRef-Bundle", "Zams OSDI bundle"),
    "bsim3v3.osdi": ("LicenseRef-BSIM3v3", "UC Berkeley BSIM3v3 (see NOTICE)"),
    "bsim4_ecl.osdi": ("ECL-2.0", "ngspice-47/src/spicelib/devices/bsim4"),
    "psp103.osdi": ("LicenseRef-Si2-CMC", "IHP Open-PDK SG13G2 PSP103 103.8.2"),
}
MEMBERS = sorted([*PAYLOAD, "manifest.json"])


def check_text(name, data):
    if name in ("NOTICE", "LICENSE"):
        text = data.decode("utf-8-sig")
        # Match the token boundaries in pdk_install.rs.
        words = re.sub(r"[\x00-\x1f\x7f-\x9f\u200b-\u200f\u2060\ufeff]", " ", text)
        if (not words.strip() or "\0" in text
                or re.search(r"(?:^|\s)(?ai:\.(?:model|lib)\b)", words)):
            raise ValueError(f"empty file or prohibited SPICE card in {name}")


def compare_builders(first, second):
    if first.samefile(second):
        raise ValueError("two separate builder directories required")
    for name in PAYLOAD:
        paths = first / name, second / name
        if any(p.is_symlink() or not p.is_file() for p in paths) or paths[0].samefile(paths[1]):
            raise ValueError(f"missing or shared builder payload: {name}")
        with paths[0].open("rb") as a, paths[1].open("rb") as b:
            if sha256(a) != sha256(b):
                raise ValueError(f"builder divergence: {name}")


def archive_name(version, target):
    if not isinstance(version, str) or not re.fullmatch(r"v?[0-9]+(\.[0-9]+){2}(-rc\.[0-9]+)?", version):
        raise ValueError("invalid version")
    if not isinstance(target, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", target):
        raise ValueError("invalid target")
    return f"zams-osdi-bundle-{version}-{target}.tar.gz"


def sha256(stream):
    digest = hashlib.sha256()
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        digest.update(block)
    return digest.hexdigest()


def entry(name, size, digest):
    if size <= 0:
        raise ValueError(f"empty file: {name}")
    license_id, source = PAYLOAD[name]
    return {
        "name": name, "size_bytes": size, "sha256": digest,
        "license": license_id, "upstream_source": source,
    }


def manifest_bytes(version, target, entries):
    manifest = {
        "schema": SCHEMA, "target": target, "version": version,
        "entries": sorted(entries, key=lambda item: item["name"]),
    }
    return (json.dumps(manifest, sort_keys=True, indent=2) + "\n").encode("utf-8")


def build(source, dest, version, target):
    archive = dest / archive_name(version, target)
    files = {}
    entries = []
    for name in PAYLOAD:
        path = source / name
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"expected regular input file: {path}")
        data = path.read_bytes()
        check_text(name, data)
        if name == "bsim4_ecl.osdi":
            require_batch(data)
        files[name] = data
        entries.append(entry(name, len(data), hashlib.sha256(data).hexdigest()))
    files["manifest.json"] = manifest_bytes(version, target, entries)
    (dest / "manifest.json").write_bytes(files["manifest.json"])

    # Suppress gzip's original filename and never copy host metadata into tar.
    with archive.open("wb") as raw, gzip.GzipFile(
        filename="", mode="wb", fileobj=raw, mtime=SOURCE_DATE_EPOCH, compresslevel=9
    ) as compressed, tarfile.open(
        fileobj=compressed, mode="w", format=tarfile.USTAR_FORMAT
    ) as tar:
        for name in MEMBERS:
            info = tarfile.TarInfo(name)
            info.size = len(files[name])
            info.mode = 0o644
            info.mtime = SOURCE_DATE_EPOCH
            info.uid = info.gid = 0
            info.uname = info.gname = ""
            tar.addfile(info, io.BytesIO(files[name]))

    with archive.open("rb") as raw:
        digest = sha256(raw)
    receipt = dest / (archive.name + ".sha256")
    receipt.write_bytes(f"{digest}  {archive.name}\n".encode("ascii"))
    return digest


def check_bundle(archive):
    # Symbol tables require random access. Use an unnamed scratch file to
    # avoid allocating the untrusted tar member size or loading native code.
    with tempfile.TemporaryFile() as bsim:
        digest = verify_contents(archive, bsim)
        with mmap.mmap(bsim.fileno(), 0, access=mmap.ACCESS_READ) as data:
            require_batch(data)
        return digest


def verify_contents(archive, bsim):
    entries = []
    seen = []
    with gzip.open(archive, "rb") as compressed, tarfile.open(fileobj=compressed, mode="r:") as tar:
        if compressed.mtime != SOURCE_DATE_EPOCH:
            raise ValueError("unexpected gzip timestamp")
        for member in tar:
            name = member.name
            # Exact flat names only, including for the manifest itself.
            if name not in MEMBERS or name in seen or member.type != tarfile.REGTYPE:
                raise ValueError(f"unsafe, unexpected or duplicate member: {name!r}")
            seen.append(name)
            if (member.mtime, member.uid, member.gid, member.uname, member.gname, member.mode) != (
                SOURCE_DATE_EPOCH, 0, 0, "", "", 0o644
            ):
                raise ValueError(f"unexpected tar metadata: {name}")
            with tar.extractfile(member) as stream:
                if name == "manifest.json":
                    if member.size > 65536:
                        raise ValueError("oversized manifest")
                    manifest_data = stream.read()
                elif name in ("NOTICE", "LICENSE"):
                    if member.size > 16 * 1024 * 1024:
                        raise ValueError(f"oversized {name}")
                    data = stream.read()
                    check_text(name, data)
                    entries.append(entry(name, member.size, hashlib.sha256(data).hexdigest()))
                elif name == "bsim4_ecl.osdi":
                    shutil.copyfileobj(stream, bsim)
                    bsim.seek(0)
                    entries.append(entry(name, member.size, sha256(bsim)))
                else:
                    entries.append(entry(name, member.size, sha256(stream)))
        if len(seen) != len(MEMBERS):
            raise ValueError(f"missing members: {sorted(set(MEMBERS) - set(seen))}")
        if seen != MEMBERS:
            raise ValueError("unsorted tar members")
        # tarfile stops at the first zero block. Read through the gzip CRC.
        if compressed.read(tarfile.RECORDSIZE).strip(b"\0") or compressed.read(1):
            raise ValueError("unexpected data after tar members")

    manifest = json.loads(manifest_data)
    if not isinstance(manifest, dict) or manifest.get("schema") != SCHEMA:
        raise ValueError("invalid manifest schema")
    version, target = manifest.get("version"), manifest.get("target")
    expected_name = archive_name(version, target)
    if archive.name.startswith("zams-osdi-bundle-") and archive.name != expected_name:
        raise ValueError("manifest version or target does not match archive name")
    # Reconstruct the canonical JSON from measured bytes. This also rejects
    # duplicate keys, extra fields, wrong types and reordered entries.
    if manifest_data != manifest_bytes(version, target, entries):
        raise ValueError("manifest mismatch: check entries, sizes and SHA-256 digests")
    with archive.open("rb") as raw:
        digest = sha256(raw)
    receipt = archive.with_name(archive.name + ".sha256")
    if receipt.exists() and receipt.read_bytes() != f"{digest}  {archive.name}\n".encode():
        raise ValueError("archive SHA-256 receipt mismatch")
    return digest


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--input-dir", type=Path)
    parser.add_argument("--second-builder", type=Path, help="independent compilation to compare before packaging")
    parser.add_argument("--output-dir", type=Path, default=Path("dist"))
    parser.add_argument("--version", default="v0.39.0")
    parser.add_argument("--target", help="release platform, e.g. linux-x86_64 or linux-aarch64")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify-reproducible", action="store_true", help="repeat deterministic packaging")
    mode.add_argument("--check-bundle", type=Path, help="check a tar.gz and its receipt if present")
    args = parser.parse_args()
    try:
        if args.check_bundle:
            print(f"{check_bundle(args.check_bundle)}  {args.check_bundle.name}")
            return
        if not args.input_dir or not args.target:
            parser.error("building requires --input-dir and --target")
        name = archive_name(args.version, args.target)
        if args.second_builder:
            compare_builders(args.input_dir, args.second_builder)
        dest = args.output_dir
        dest.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=dest) as first:
            digest = build(args.input_dir, Path(first), args.version, args.target)
            if args.verify_reproducible:
                with tempfile.TemporaryDirectory(dir=dest) as second:
                    other = build(args.input_dir, Path(second), args.version, args.target)
                    if digest != other:
                        raise ValueError(f"non-reproducible archive: {digest} != {other}")
            for file in Path(first).iterdir():
                file.replace(dest / file.name)
        print(f"{digest}  {name}")
    except (ValueError, OSError, EOFError, RecursionError, tarfile.TarError, zlib.error) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
