"""Stage trusted offline inputs. Rust validates the ABI before publication."""
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fingerprint(base, paths):
    rows = [(p.relative_to(base).as_posix(), sha(p)) for p in sorted(paths) if p.is_file()]
    return hashlib.sha256(json.dumps(rows).encode()).hexdigest()


def stage_tree(base, target, index, overlay=False):
    """Preserve the relative include closure. Never glob alternative pinouts."""
    base = base.resolve(strict=True)
    pending = [base / index]
    include = re.compile(r"""^\s*(\.inc(?:lude)?|include|\.lib)\s+(?:"([^"]+)"|'([^']+)'|([^\s;]+))(.*)$""", re.I)
    seen = set()
    while pending:
        path = pending.pop()
        rel = path.relative_to(base)
        if rel in seen:
            continue
        seen.add(rel)
        data = path.read_bytes()
        if overlay and rel.name == "sky130_fd_pr__nfet_05v0_nvt.pm3.spice":
            data = data.replace(b'include "sky130_fd_pr__esd_nfet_05v0_nvt.pm3"',
                                b'.include "../esd_nfet_05v0_nvt/sky130_fd_pr__esd_nfet_05v0_nvt.pm3.spice"')
        if overlay and rel.as_posix() == index:
            # Explicit four-terminal bipolar models omitted by the legacy index.
            def bipolar(match):
                corner = {"ss": "s", "ff": "f"}.get(match[1].lower(), "t")
                return (match[0] + "\n* Zams bipolar overlay\n"
                        '.include "../cells/cap_var_hvt/sky130_fd_pr__cap_var_hvt.model.spice"\n'
                        f'.include "../cells/npn_05v5/sky130_fd_pr__npn_05v5__{corner}.corner.spice"\n'
                        '.include "../cells/pnp_05v5/sky130_fd_pr__pnp_05v5_W3p40L3p40.model.spice"')
            data = re.sub(r"(?im)^\.lib[ \t]+(tt|ss|sf|fs|ff)\b", bipolar, data.decode()).encode()
        out = target / rel
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(data)
        for n, line in enumerate(data.decode().splitlines(), 1):
            m = include.match(line)
            if not m or (m[1].lower() == ".lib" and not re.split(r"[;$]", m[5])[0].strip()):
                continue
            operand = Path(m[2] or m[3] or m[4])
            child = Path(os.path.normpath(path.parent / operand))
            if (operand.is_absolute() or base not in child.parents or not child.is_file()
                    or child.resolve() != child):
                raise ValueError(f"{path}:{n}: missing or unsafe include {operand}")
            pending.append(child)


def package(kit, src, archive, overlay):
    import gzip
    import io
    import tarfile
    import tempfile
    index, engine = {"sky130": ("models/sky130.lib.spice", "bsim4_ecl"),
                     "gf180mcu": ("sm141064.ngspice", "bsim4_ecl"),
                     "sg13g2": ("cornerMOSlv.lib", "psp103")}[kit]
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp)
        stage_tree(src, target, index, overlay)
        entries = [{"path": p.relative_to(target).as_posix(), "sha256": sha(p),
                    "size_bytes": p.stat().st_size} for p in sorted(target.rglob("*")) if p.is_file()]
        manifest = dict(schema="zams.osdi-bundle/2", target="any", kit=kit,
                        engines=[engine], index=index, entries=entries)
        with archive.open("wb") as stream, gzip.GzipFile(filename="", mode="wb", fileobj=stream, mtime=0) as gz:
            with tarfile.open(fileobj=gz, mode="w") as tar:
                for name in ["manifest.json"] + [e["path"] for e in entries]:
                    data = json.dumps(manifest, sort_keys=True).encode() if name == "manifest.json" else (target / name).read_bytes()
                    info = tarfile.TarInfo(name)
                    info.size = len(data)
                    tar.addfile(info, io.BytesIO(data))
    print(sha(archive), archive.name)


if sys.argv[1] == "--pack":
    package(sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4]), "--bipolar-overlay" in sys.argv[5:])
    sys.exit(0)


if sys.argv[1] == "--verify-cards":
    installed = Path(sys.argv[2])
    try:
        digest = fingerprint(installed, installed.rglob("*"))
    except OSError as error:
        sys.exit(f"cannot verify model cards in {installed}: {error}")
    if digest != installed.name:
        sys.exit(f"PDK model card SHA-256 mismatch for {installed}")
    sys.exit(0)


root, cache, stage = map(Path, sys.argv[1:4])
kit, model = sys.argv[4:6]
# Only legacy bundles without source metadata need checkout timestamps.
source_dir = (Path(sys.argv[6]) if len(sys.argv) > 6 else
              Path(__file__).resolve().parents[2] / "zams-osdi/pdk")
dest = stage / "object" / model
cards = stage / "cards"


def unique_fields(pairs):
    fields = dict(pairs)
    if len(fields) != len(pairs):
        raise ValueError("duplicate JSON field")
    return fields


def stale_ecl(src, builder_digest):
    if model != "bsim4_ecl.osdi":
        return False
    sources = []
    if source_dir.is_dir():
        sources = [source_dir / p.name for p in (stage / "builder").iterdir()]
        if fingerprint(source_dir, sources) != builder_digest:
            return True
    sidecar = src.with_suffix(".osdi.sources.sha256")
    if sidecar.exists() or sidecar.is_symlink():
        return sidecar.read_text().strip().lower() != builder_digest
    # Keep the legacy timestamp check, but remember which adapter sources
    # were used with these exact bytes even if a checkout preserves mtimes.
    stamp = src.stat().st_mtime_ns
    if any(p.stat().st_mtime_ns > stamp for p in sources):
        return True
    cached = cache / sha(src) / sidecar.name
    return cached.is_file() and cached.read_text().strip() != builder_digest


def prebuilt(src):
    manifest = root / "pdk_manifest.json"
    sidecar = src.with_suffix(".osdi.sha256")
    expected = []
    if manifest.exists() or manifest.is_symlink():
        try:
            bundle = json.loads(manifest.read_text(), object_pairs_hook=unique_fields)
            entries = bundle["osdi_libraries"]
            hashes = [e["sha256"] for e in entries if e["file"] == model]
        except (ValueError, KeyError, TypeError) as error:
            sys.exit(f"{manifest}: invalid SHA-256 manifest: {error}")
        if len(hashes) != 1:
            sys.exit(f"{manifest}: expected one SHA-256 for {model}")
        expected.extend(hashes)
    if sidecar.exists() or sidecar.is_symlink():
        expected.append(sidecar.read_text().strip())
    if not expected:
        sys.exit(f"{src}: missing SHA-256; supply {manifest.name} or {sidecar.name}")

    # Stage precisely the bytes checked against every supplied checksum.
    data = src.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if any(not isinstance(value, str) or value.lower() != digest for value in expected):
        sys.exit(f"{src}: SHA-256 mismatch")
    dest.write_bytes(data)
    return digest


def psp103_inputs(src, tool):
    # Use the toolchain pins embedded in zams, never a list from the bundle.
    pins = stage / "builder/osdi-inputs.sha256"
    expected = {}
    for line in pins.read_text().splitlines():
        if line.startswith("#"):
            continue
        digest, name = line.split()
        expected[name] = digest
    # Compile a private copy so additional files (including discipline.h)
    # cannot shadow OpenVAF's built-in headers.
    inputs = stage / "psp103"
    inputs.mkdir()
    for name, digest in expected.items():
        path = Path(name)
        if path.parent != Path("ihp_sg13g2/psp103"):
            continue
        if path.name != "psp103.va" and path.suffix != ".include":
            continue
        if path.name == "PSP103_nqs_macrodefs.include":
            continue
        target = inputs / path.name
        shutil.copyfile(src / path.name, target)
        if sha(target) != digest:
            sys.exit(f"{src / path.name}: SHA-256 mismatch")
    if sha(tool) != expected["bin/openvaf-r"]:
        sys.exit(f"{tool}: SHA-256 mismatch")
    return inputs, fingerprint(inputs, inputs.iterdir()) + expected["bin/openvaf-r"]


def asap7_inputs(prefix, target):
    target.mkdir()
    base = root / prefix
    if prefix == "pdk_models/" and not (base / "code/bsimcmg/vacode").is_dir():
        # Older bundles keep the upstream checkout one directory deeper.
        matches = list(base.glob("*/code/bsimcmg/vacode"))
        if len(matches) != 1:
            sys.exit(f"{base}: expected one BSIM-CMG source tree")
        base = matches[0].parents[2]
    for line in (stage / "builder/asap7.sha256").read_text().splitlines():
        digest, name = line.split()
        if name.startswith(prefix):
            path = target / Path(name).name
            shutil.copyfile(base / name.removeprefix(prefix), path)
            if sha(path) != digest:
                sys.exit(f"{name}: SHA-256 mismatch")


def build():
    if kit == "asap7":
        inputs = stage / "cmg"
        asap7_inputs("pdk_models/", inputs)
        tool = root / "bin/openvaf-r"
        pins = stage / "builder/asap7.sha256"
        if sha(tool) != pins.read_text().split()[0]:
            sys.exit(f"{tool}: SHA-256 mismatch")
        key = sha(pins)
        command = [tool, "--target_cpu", "generic", "-D__NGSPICE__", inputs / "bsimcmg.va", "-o", dest]
    elif kit == "sg13g2":
        sources = [root / p for p in ("ihp_sg13g2/psp103",
                   "pdk_models/ihp-sg13g2-models/verilog-a/psp103", "psp103", ".")]
        src = next((p for p in sources if (p / "psp103.va").is_file()), None)
        if not src:
            sys.exit(f"{root}: need {model} or psp103.va and its includes")
        override = os.getenv("ZAMS_OPENVAF_BIN")
        tool = Path(override) if override else root / "bin/openvaf-r"
        if os.name == "nt" and not tool.suffix:
            tool = tool.with_suffix(".exe")
        if not tool.is_file() and not override:
            tool = shutil.which("openvaf-r") or "openvaf-r"
        tool = Path(tool).resolve(strict=True)
        inputs, key = psp103_inputs(src, tool)
        command = [tool, "--target_cpu", "generic", inputs / "psp103.va", "-o", dest]
    else:
        inputs = [root / "osdi.h", root / "tarballs/ngspice-47.tar.gz"]
        if not all(p.is_file() for p in inputs):
            sys.exit(f"{root}: need {model} or osdi.h and tarballs/ngspice-47.tar.gz")
        # A staged model can be installed on a different CPU than the builder.
        machine = platform.machine().lower()
        march = {"x86_64": "x86-64", "amd64": "x86-64",
                 "aarch64": "armv8-a", "arm64": "armv8-a"}.get(machine)
        flags = ["--march", march] if os.name != "nt" and march else []
        key = fingerprint(root, inputs) + builder_digest + json.dumps([os.name, machine, flags])
        command = [sys.executable, "-I", stage / "builder/prepare_bsim4_ecl.py", *flags, root, dest]
    key = hashlib.sha256((model + key).encode()).hexdigest()
    (stage / "key").write_text(key)
    record = cache / ("build-" + key)
    if record.is_file():
        digest = record.read_text()
        if len(digest) == 64 and all(c in "0123456789abcdef" for c in digest):
            hit = cache / digest / model
            sidecar = hit.with_suffix(".osdi.sha256")
            if (hit.is_file() and sidecar.is_file() and sidecar.read_text() == digest
                    and sha(hit) == digest):
                shutil.copyfile(hit, dest)
                return digest
    subprocess.run(command, cwd=stage, check=True)
    return sha(dest)


def stage_cards():
    if kit == "asap7":
        asap7_inputs("asap7/", cards)
        with (cards / "asap7.lib").open("w") as out:
            print('* ASAP7 is predictive, not silicon-correlated', file=out)
            for corner in ("tt", "ss", "ff"):
                print(f".lib {corner}", file=out)
                print(f".include 7nm_{corner.upper()}_160803.pm", file=out)
                print(f".endl {corner}", file=out)
        return
    if kit == "sg13g2":
        for sub in ("pdk_models/ihp-sg13g2-models/models", "ihp_sg13g2/models", "models", "."):
            src = root / sub
            if (src / "cornerMOSlv.lib").is_file():
                cards.mkdir()
                for p in src.glob("*.lib"):
                    shutil.copyfile(p, cards / p.name)
                return
    if kit == "sky130":
        src = root / "pdk_models/sky130-models"
        if not (src / "models/sky130.lib.spice").is_file():
            src = root
        index = src / "models/sky130.lib.spice"
        if not index.is_file():
            return
        stage_tree(src, cards, "models/sky130.lib.spice")


try:
    sidecar = dest.with_suffix(".osdi.sha256")
    if dest.exists():
        # Standalone SKY130 cards reuse the installed, verified Berkeley engine.
        if not sidecar.is_file() or sidecar.read_text() != sha(dest):
            sys.exit(f"{dest}: missing or mismatched SHA-256")
    else:
        builder = stage / "builder"
        builder_digest = fingerprint(builder, builder.iterdir())
        for path in (root / "osdi" / model, root / model):
            if path.is_file():
                if stale_ecl(path, builder_digest):
                    # build() keys cache hits on every embedded source and
                    # checked offline input. Missing inputs must fail closed.
                    digest = build()
                else:
                    digest = prebuilt(path)
                break
        else:
            digest = build()
        sidecar.write_text(digest)
        if model == "bsim4_ecl.osdi":
            dest.with_suffix(".osdi.sources.sha256").write_text(builder_digest)
    stage_cards()
    if cards.exists():
        key = fingerprint(cards, cards.rglob("*"))
        (stage / "cards-key").write_text(key)
        existing = cache / key
        if existing.is_dir():
            for path in cards.rglob("*"):
                if path.is_file():
                    target = existing / path.relative_to(cards)
                    if not target.is_file() or sha(target) != sha(path):
                        target.parent.mkdir(parents=True, exist_ok=True)
                        path.replace(target)
except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
    sys.exit(f"{kit}: {error}")
