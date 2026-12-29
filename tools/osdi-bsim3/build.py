# SPDX-License-Identifier: Apache-2.0
"""Build both fixed-revision OSDI models outside the Cargo workspace."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

from prepare import prepare

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PIN = json.loads((HERE / "PIN.json").read_text())
MODELS = PIN["models"]


def checked(data, expected, name):
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {name}, expected {expected}")
    return data


def archive_bytes(cache, offline):
    path = cache / PIN["archive"]
    if path.exists():
        return checked(path.read_bytes(), PIN["sha256"], path)
    if offline:
        raise ValueError(f"offline cache miss: {path}")
    with urllib.request.urlopen(PIN["url"], timeout=60) as response:
        data = checked(response.read(), PIN["sha256"], PIN["url"])
    cache.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=cache) as tmp:
        staged = Path(tmp) / path.name
        staged.write_bytes(data)
        staged.replace(path)
    return data


def sources(archive):
    def read(name):
        member = archive.getmember("ngspice-47/" + name)
        if not member.isfile():
            raise ValueError(f"expected regular file: {name}")
        return archive.extractfile(member).read()

    copying = checked(read("COPYING"), PIN["COPYING"], "COPYING")
    trees = {}
    for model, spec in MODELS.items():
        directory = spec["directory"]
        prefix = directory.replace("bsim3", "b3")
        base = f"src/spicelib/devices/{directory}/"
        license_name = "B3TERMS_OF_USE"
        terms = checked(read(base + license_name), PIN[license_name], base + license_name)
        names = [directory + "def.h", directory + "ext.h"]
        names += [prefix + suffix + ".c" for suffix in
                  ("", "mpar", "par", "set", "check", "temp", "ld", "acld", "noi", "ask")]
        trees[model] = {n: read(base + n) for n in names}
        if ("BSIM3v" + spec["version"]).encode() not in trees[model][prefix + ".c"]:
            raise ValueError(f"wrong revision: {model}")
    return trees, terms, copying


def native(args, work):
    data = archive_bytes(args.cache_dir, args.offline)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        trees, terms, copying = sources(archive)
    header = ROOT / "crates/zams-osdi/tests/osdi_mock/osdi_0_4.h"
    (work / "osdi.h").write_bytes(checked(header.read_bytes(), PIN["osdi.h"], header))
    (work / "B3TERMS_OF_USE").write_bytes(terms)
    (work / "COPYING").write_bytes(copying)
    shutil.copyfile(HERE / "PIN.json", work / "PIN.json")
    notices = {"UC Berkeley BSIM Research Group", PIN["url"], PIN["commit"]}
    for name, files in trees.items():
        notices.update(line.strip(" /*\t") for data in files.values()
                       for line in data.decode().splitlines() if "copyright" in line.lower())
        stage = work / name
        stage.mkdir()
        prepare(files, stage)
        subprocess.run([os.environ.get("CC", "cc"), "-std=c11", "-O2", "-fPIC",
                        "-ffp-contract=off", "-shared", "-Wl,-z,defs", "-I.", "-I..",
                        f'-DDESCRIPTOR="{name}"', str(HERE / "model.c"), "-lm",
                        "-o", "../" + name + ".osdi"], cwd=stage, check=True)
    (work / "NOTICE").write_text("\n".join(sorted(notices)) + "\n")
    return ["B3TERMS_OF_USE", "COPYING", "NOTICE", "PIN.json"]


def verilog_a(pin_path, compiler, work):
    """Compile a separate, reviewed local Verilog-A source bundle."""
    pin = json.loads(pin_path.read_text())
    if not pin["repository"] or not re.fullmatch("[0-9a-f]{40}", pin["commit"]):
        raise ValueError("expected repository and full Verilog-A commit")
    if pin["versions"] != {n: spec["version"] for n, spec in MODELS.items()}:
        raise ValueError("expected both BSIM3 revisions")
    files = pin["files"]
    roots = {n: f"{n}/{n}.va" for n in MODELS}
    for name in ("LICENSE", "NOTICE", *roots.values()):
        if name not in files:
            raise ValueError(f"missing pin for {name}")
    # Copy only verified bytes. A cache sibling must never supply an
    # unpinned include to the compiler.
    for name, digest in files.items():
        path = Path(name)
        if (not re.fullmatch(r"[a-zA-Z0-9._/+-]+", name) or path.is_absolute()
                or ".." in path.parts or path.as_posix() != name
                or (name not in ("LICENSE", "NOTICE") and path.parts[0] not in MODELS)):
            raise ValueError(f"invalid source path: {name}")
        source = pin_path.parent / name
        if source.resolve() != source.absolute() or not source.is_file():
            raise ValueError(f"expected regular file: {name}")
        data = checked(source.read_bytes(), digest, name)
        if not data.strip():
            raise ValueError(f"empty file: {name}")
        (work / name).parent.mkdir(parents=True, exist_ok=True)
        (work / name).write_bytes(data)
    for model, name in roots.items():
        if not re.search(rf"\bmodule\s+{model}\s*\(", (work / name).read_text()):
            raise ValueError(f"expected module {model} in {name}")
    for model, name in roots.items():
        subprocess.run([compiler, "--target_cpu", "generic", "-o", model + ".osdi", name],
                       cwd=work, check=True)
    (work / "PIN.json").write_text(json.dumps(pin, indent=2, sort_keys=True) + "\n")
    return ["LICENSE", "NOTICE", "PIN.json"]


def main():
    root = Path(os.environ.get("ZAMS_OSDI_DIR", ROOT / "third_party/osdi"))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=root / "osdi")
    parser.add_argument("--cache-dir", type=Path, default=root / "tarballs")
    parser.add_argument("--offline", action="store_true", help="never download missing inputs")
    parser.add_argument("--va-pin", type=Path,
                        help="build a trusted local Verilog-A pair using OPENVAF_BIN")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="bsim3-") as tmp:
        work = Path(tmp)
        if args.va_pin:
            default = root / "bin/openvaf-r"
            compiler = os.environ.get("OPENVAF_BIN", default if default.exists() else "openvaf-r")
            executable = shutil.which(str(compiler))
            if not executable:
                parser.error(f"cannot find OpenVAF: {compiler}")
            licenses = verilog_a(args.va_pin.resolve(), Path(executable).absolute(), work)
        else:
            licenses = native(args, work)
        outputs = [name + ".osdi" for name in MODELS]
        digests = set()
        for name in outputs:
            path = work / name
            if not path.is_file() or not path.stat().st_size:
                raise ValueError(f"missing compiler output: {name}")
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            if digest in digests:
                raise ValueError("expected distinct BSIM3 libraries")
            digests.add(digest)
            (work / (name + ".sha256")).write_text(digest + "\n")
            print(f"{digest}  {name}")
        notices = args.out_dir / "LICENSES/bsim3"
        notices.mkdir(parents=True, exist_ok=True)
        destinations = [notices / n for n in licenses]
        for name in outputs:
            destinations.extend([args.out_dir / name, args.out_dir / (name + ".sha256")])
        for dest in destinations:
            if dest.is_symlink() or (dest.exists() and not dest.is_file()):
                raise ValueError(f"expected regular output: {dest}")
        for dest in destinations:
            source = work / dest.name
            if dest.exists() and dest.read_bytes() == source.read_bytes():
                continue
            with tempfile.TemporaryDirectory(dir=dest.parent) as stage:
                staged = Path(stage) / dest.name
                shutil.copy(source, staged)
                staged.replace(dest)


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, tarfile.TarError, subprocess.CalledProcessError) as error:
        sys.exit(f"bsim3: {error}")
