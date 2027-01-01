# SPDX-License-Identifier: Apache-2.0
"""Transfer only the expected binaries between the isolated release jobs."""
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile


TOOLCHAINS = {"cosim-veryl": "1.100.0", "cosim-celox": "1.100.1", "cosim-xezim": "1.100.0"}
HOSTS = {
    "linux-x86_64": "x86_64-unknown-linux-gnu",
    "linux-aarch64": "aarch64-unknown-linux-gnu",
    "windows-x86_64": "x86_64-pc-windows-msvc",
}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def inputs(package, target):
    if package == "cosim-xezim":
        if not target.startswith("linux-"):
            raise ValueError(f"Xezim is unavailable for {target}")
        yield Path("target/release/zams-xezim"), 0o755
        yield Path("target/release/xezim-LICENSE"), 0o644
        return
    binary = package.removeprefix("cosim-") + "-cosim"
    if target == "windows-x86_64":
        binary += ".exe"
    # Set explicit POSIX modes even when creating the archive on Windows.
    yield Path(f"tools/zams-{package}/target/release") / binary, 0o755


def provenance(package, target, sha, rustc, digest):
    if not re.fullmatch("[0-9a-f]{40}", sha):
        raise ValueError("invalid github.sha")
    if (f"release: {TOOLCHAINS[package]}" not in rustc.splitlines()
            or f"host: {HOSTS[target]}" not in rustc.splitlines()):
        raise ValueError(f"unexpected compiler for {package}-{target}")
    # Xezim is built from pinned upstream commits outside the Cargo workspaces.
    tool = Path(f"tools/zams-{package}")
    field, filename = ("pin_sha256", "PIN.json") if package == "cosim-xezim" else ("cargo_lock_sha256", "Cargo.lock")
    return {
        "github.sha": sha,
        "package": package,
        "target": target,
        "rustc": rustc,
        "source_tree": subprocess.check_output(["git", "rev-parse", "HEAD^{tree}"], text=True).strip(),
        field: sha256(tool / filename),
        "archive_sha256": digest,
    }


def pack(package, target, sha):
    directory = Path("intermediate")
    directory.mkdir()
    archive = directory / f"{package}-{target}.tar.gz"
    with tarfile.open(archive, "w:gz") as tar:
        for path, mode in inputs(package, target):
            info = tar.gettarinfo(str(path), arcname=path.name)
            if not info.isfile():
                raise ValueError(f"expected regular file: {path}")
            info.mode = mode
            with path.open("rb") as stream:
                tar.addfile(info, stream)
    digest = sha256(archive)
    record = provenance(package, target, sha, Path("rustc-version.txt").read_text(), digest)
    (directory / f"{archive.name}.sha256").write_bytes(f"{digest}  {archive.name}\n".encode())
    (directory / "provenance.json").write_text(json.dumps(record, indent=2) + "\n")


def verify(package, target, sha):
    directory = Path("intermediate") / package
    archive = directory / f"{package}-{target}.tar.gz"
    checksum = directory / f"{archive.name}.sha256"
    metadata = directory / "provenance.json"
    if set(directory.iterdir()) != {archive, checksum, metadata}:
        raise ValueError(f"unexpected files in {directory}")
    digest = sha256(archive)
    if checksum.read_bytes() != f"{digest}  {archive.name}\n".encode():
        raise ValueError(f"checksum mismatch for {archive}")
    record = json.loads(metadata.read_text())
    if record.get("github.sha") != sha:
        raise ValueError(f"github.sha mismatch for {archive}")
    if record != provenance(package, target, sha, record["rustc"], digest):
        raise ValueError(f"provenance mismatch for {archive}")
    return archive


def unpack(target, sha):
    # Verify the exact platform inventory against this checkout before writing executables.
    packages = {"cosim-veryl", "cosim-celox"}
    if target.startswith("linux-"):
        packages.add("cosim-xezim")
    if {path.name for path in Path("intermediate").iterdir()} != packages:
        raise ValueError(f"unexpected or missing intermediates for {target}")
    archives = {package: verify(package, target, sha) for package in sorted(packages)}
    output = Path("runners")
    output.mkdir()
    for package, archive in archives.items():
        with tarfile.open(archive, "r:gz") as tar:
            expected = {path.name: mode for path, mode in inputs(package, target)}
            if sorted(tar.getnames()) != sorted(expected):
                raise ValueError(f"unexpected members in {archive}")
            for member in tar.getmembers():
                mode = expected[member.name]
                if not member.isfile() or member.mode != mode:
                    raise ValueError(f"unexpected type or mode for {member.name}")
                path = output / member.name
                with tar.extractfile(member) as source, path.open("xb") as dest:
                    shutil.copyfileobj(source, dest)
                path.chmod(mode)


if __name__ == "__main__":
    if sys.argv[1] == "pack":
        pack(*sys.argv[2:])
    elif sys.argv[1] == "unpack":
        unpack(*sys.argv[2:])
    else:
        sys.exit("expected pack PACKAGE TARGET SHA or unpack TARGET SHA")
