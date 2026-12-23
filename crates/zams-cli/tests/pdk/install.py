"""Exercise native binding in an isolated cache, including without a PDK bundle."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def run(*args, error=None, stale=None, **overrides):
    result = subprocess.run([sys.argv[1], *args], cwd=work, capture_output=True,
                            env={**env, **overrides})
    if error:
        assert result.returncode == 1 and not result.stdout and error in result.stderr, result
    else:
        assert result.returncode == 0, result
    if stale is not None:
        assert result.stderr.count(b"ZAMS_OSDI_TIME_INDEPENDENT_STAMP") == int(stale), result
        if stale:
            assert b"zams pdk install bsim4-ecl" in result.stderr, result
    return result.stdout


def doctor():
    report = json.loads(run("pdk", "doctor", "--format", "json"))
    assert report["schema_version"] == 1
    return report["pdks"]


def install(kit, *args, **overrides):
    path = Path(os.fsdecode(run("pdk", "install", kit, *args, **overrides)).strip())
    assert cache in path.parents
    assert path.parent.name == hashlib.sha256(path.read_bytes()).hexdigest()
    return path


def replay(deck, path):
    (work / "dut.sp").write_text(deck)
    args = ["dc", "--netlist", "dut.sp", "--probe", "v(out)"]
    reference = run(*args, "--osdi", path, "--threads", "1")
    assert len(reference.splitlines()) >= 2
    for n in ("1", "20"):
        assert run(*args, "--threads", n) == reference


def check_sky130_cards(engine):
    bundle = work / "cards-only"
    tree = bundle / "pdk_models/sky130-models"
    models = tree / "models"
    (models / "parameters").mkdir(parents=True)
    (models / "parameters/lod.spice").write_text("* parameters\n")
    includes = ""
    for cell in ("nfet_01v8", "pfet_01v8"):
        folder = tree / "cells" / cell
        folder.mkdir(parents=True)
        for suffix in ("tt.corner", "tt.pm3", "mismatch.corner"):
            (folder / f"sky130_fd_pr__{cell}__{suffix}.spice").write_text("* cell\n")
        includes += f'.include "../cells/{cell}/sky130_fd_pr__{cell}__tt.corner.spice"\n'
    index = models / "sky130.lib.spice"
    for root, header in [(tree, ".LIB tt"), (bundle, "  .lib tt ; comment")]:
        index.write_text(f"{header}\n{includes}.ENDL tt\n")
        assert install("sky130", "--from", root) == engine
        entry = doctor()["sky130"]
        assert entry["installed"]
        assert Path(entry["library"]).read_text() == f".lib tt\n.include lod.spice\n{includes}.endl tt\n"
    index.write_text("* no supported corners\n")
    run("pdk", "install", "sky130", "--from", bundle, error=b"no supported")
    assert doctor()["sky130"]["installed"]


def check_gf180mcu_cards(engine):
    root = work / "gf180mcu-cards"
    models = root / "libs.tech/ngspice"
    models.mkdir(parents=True)
    index = models / "sm141064.ngspice"
    index.write_text(".lib typical\n.include device.inc\n.endl typical\n")
    device = models / "device.inc"
    device.write_text(".model foo nmos level=54\n")
    assert install("gf180mcu", "--from", root) == engine
    entry = doctor()["gf180mcu"]
    assert entry["installed"] and Path(entry["path"]) == engine, entry
    library = Path(entry["library"])
    assert cache in library.parents and library.read_bytes() == index.read_bytes()
    assert library.with_name(device.name).read_bytes() == device.read_bytes()
    replay("GF180\n.lib gf180mcu typical\nVd d 0 1\nR1 d out 1\nM1 out 0 0 0 foo\n.op\n", engine)


def check_sg13g2_card_digest():
    root = work / "sg"
    root.mkdir()
    model = root / "psp103.osdi"
    subprocess.run(["cc", "-shared", "-fPIC", "-O2", "-I", "../../../zams-osdi/tests/osdi_mock",
                    '-DMODEL_NAME="PSP103VA"', "router_model.c", "-o", model], check=True)
    model.with_suffix(".osdi.sha256").write_text(hashlib.sha256(model.read_bytes()).hexdigest())
    (root / "cornerMOSlv.lib").write_text(".lib mos_tt\n.include devices.lib\n.endl mos_tt\n")
    (root / "devices.lib").write_text("* original\n")
    args = ("sg13g2", "--from", root)
    install(*args)
    entry = doctor()["sg13g2"]
    assert entry["installed"]
    card = Path(entry["library"]).with_name("devices.lib")
    card.write_text("* modified\n")
    damaged = doctor()["sg13g2"]
    assert not damaged["installed"] and "SHA-256" in damaged["status"], damaged
    assert card.read_text() == "* modified\n"
    install(*args)
    assert doctor()["sg13g2"]["installed"] and card.read_text() == "* original\n"


with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    cache = work / 'cache "dir"'
    env = dict(os.environ, ZAMS_CACHE_DIR=str(cache), ZAMS_OSDI_DIR=str(work / "absent"))
    # A distributed executable resolves its fallback from its new location.
    package = work / "package"
    package.mkdir()
    binary = shutil.copy(sys.argv[1], package)
    report = subprocess.check_output([binary, "pdk", "doctor", "--format", "json"],
                                     cwd=work, env={**env, "ZAMS_OSDI_DIR": ""})
    assert Path(json.loads(report)["osdi_dir"]) == package / "third_party/osdi"
    assert not any(entry["installed"] for entry in doctor().values())
    assert not cache.exists() and b"sg13g2" in run("pdk", "doctor")
    run("pdk", "install", "unknown", error=b"Usage")
    run("pdk", "install", "sg13g2", "--from", work, error=b"psp103")
    src = work / "bsim4_ecl.osdi"
    subprocess.run(["cc", "-shared", "-fPIC", "-O2", "-I", "../../../zams-osdi/tests/osdi_mock",
                    '-DMODEL_NAME="bsim4_ecl"', "router_model.c", "-o", src], check=True)
    args = ("bsim4-ecl", "--from", work)
    manifest = work / "pdk_manifest.json"
    sidecar = src.with_suffix(".osdi.sha256")
    digest = hashlib.sha256(src.read_bytes()).hexdigest()
    entry = {"file": src.name, "sha256": digest}
    run("pdk", "install", *args, error=b"missing SHA-256")
    for value in ["invalid", "0" * 64]:
        sidecar.write_text(value)
        run("pdk", "install", *args, error=b"SHA-256")
    sidecar.unlink()
    for entries in [[], [entry, entry], [{"file": src.name, "sha256": "0" * 64}]]:
        manifest.write_text(json.dumps({"osdi_libraries": entries}))
        run("pdk", "install", *args, error=b"SHA-256")
    for malformed in ["{", '{"osdi_libraries":null}',
                      '{"osdi_libraries": [], "osdi_libraries": [' + json.dumps(entry) + ']}']:
        manifest.write_text(malformed)
        run("pdk", "install", *args, error=b"SHA-256")
    assert not doctor()["bsim4-ecl"]["installed"]
    manifest.write_text(json.dumps({"osdi_libraries": [entry]}))
    path = install(*args)
    sidecar.write_text("0" * 64)
    run("pdk", "install", *args, error=b"SHA-256")
    manifest.unlink()
    sidecar.write_text(digest + "\n")
    sources = src.with_suffix(".osdi.sources.sha256")
    cached_sources = path.with_suffix(".osdi.sources.sha256")
    adapter = cached_sources.read_text()
    assert len(bytes.fromhex(adapter)) == 32
    # Stale content must be detected even with the original timestamps.
    for record in (sources, cached_sources):
        record.write_text("0" * 64)
        run("pdk", "install", *args, error=b"ngspice-47.tar.gz")
        record.unlink()
    assert install(*args) == path and cached_sources.read_text() == adapter
    fresh = src.stat()
    # Public tarballs normalize builder source mtimes to the Unix epoch.
    os.utime(src, ns=(fresh.st_atime_ns, -1_000_000_000))
    run("pdk", "install", *args, error=b"ngspice-47.tar.gz")
    sources.write_text(adapter + "\n")
    assert install(*args) == path
    sources.unlink()
    os.utime(src, ns=(fresh.st_atime_ns, fresh.st_mtime_ns))
    stamp = path.stat().st_mtime_ns
    assert install(*args) == path and path.stat().st_mtime_ns == stamp
    assert doctor()["bsim4-ecl"]["path"] == str(path)
    (work / "cells.lib").write_text(".lib tt\n.model foo nmos level=54\n.endl tt\n")
    replay("local\n.lib cells.lib tt\nVd d 0 1\nR1 d out 1\nM1 out 0 0 0 foo\n.op\n", src)
    manifest.write_text('{"osdi_libraries":[]}')
    run("pdk", "install", *args, error=b"SHA-256")
    assert doctor()["bsim4-ecl"]["installed"]
    dc = ["dc", "--netlist", "dut.sp", "--probe", "v(out)"]
    other = work / "other.osdi"
    subprocess.run(["cc", "-shared", "-fPIC", "-O2", "-I", "../../../zams-osdi/tests/osdi_mock",
                    '-DMODEL_NAME="other"', "router_model.c", "-o", other], check=True)
    expected = run(*dc, stale=True)
    assert run(*dc, "--osdi", src, stale=False) == expected
    assert run(*dc, "--osdi", other) == expected
    dut = work / "dut.sp"
    original = dut.read_text()
    dut.write_text(original.replace(".op", "pre_osdi other.osdi\n.op"))
    assert run(*dc) == expected
    dut.write_text(original)
    installed_sum = path.with_suffix(".osdi.sha256")
    installed_sum.unlink()
    run(*dc, error=b"SHA-256")
    assert not doctor()["bsim4-ecl"]["installed"]
    installed_sum.write_text(digest)
    path.write_bytes(b"broken")
    assert not doctor()["bsim4-ecl"]["installed"]
    run(*dc, error=b"SHA-256")
    run(*dc, "--osdi", src)
    manifest.unlink()
    assert install(*args) == path
    assert doctor()["bsim4-ecl"]["installed"]
    check_sky130_cards(path)
    check_gf180mcu_cards(path)
    check_sg13g2_card_digest()

    bundle = Path(sys.argv[2])
    if bundle.is_dir():
        env.update(ZAMS_OSDI_DIR=str(bundle))
        cache = work / "real"
        env.update(ZAMS_CACHE_DIR=str(cache))
        source = bundle / "ihp_sg13g2/psp103"
        if source.is_dir():
            private = shutil.copytree(source, work / "psp103")
            compiler = str(bundle / "bin/openvaf-r")
            sg = ("sg13g2", "--from", private)
            run("pdk", "install", *sg, ZAMS_OPENVAF_BIN=str(src), error=b"SHA-256")
            built = install(*sg, ZAMS_OPENVAF_BIN=compiler)
            assert install(*sg, ZAMS_OPENVAF_BIN=compiler) == built
            (private / "PSP103_module.include").write_text("changed")
            run("pdk", "install", *sg, ZAMS_OPENVAF_BIN=compiler, error=b"SHA-256")
        psp = install("sg13g2")
        # A valid but stale prebuilt must give way to the pinned offline build.
        if (bundle / "tarballs/ngspice-47.tar.gz").is_file() and (bundle / "osdi.h").is_file():
            for name in ("osdi.h", "tarballs"):
                (work / name).symlink_to(bundle.resolve() / name)
            sources.write_text("0" * 64)
            rebuilt = install(*args)
            assert rebuilt.parent.name != digest
            assert rebuilt.with_suffix(".osdi.sources.sha256").read_text() == adapter
            assert install(*args, CC="unavailable") == rebuilt
        bsim = install("sky130", "--from", bundle)
        assert install("bsim4-ecl", CC="unavailable") == bsim
        assert install("sky130", "--from", bundle / "pdk_models/sky130-models") == bsim
        env.update(ZAMS_OSDI_DIR=str(work / "absent"))
        pdks = doctor()
        for kit in ("sg13g2", "sky130", "bsim4-ecl"):
            assert pdks[kit]["installed"], pdks[kit]
        assert not pdks["gf180mcu"]["installed"]
        common = "\nVdd rail 0 1.2\nVin gate 0 0.55\nRd rail out 3k\n.dc Vin 0.45 0.65 0.1\n"
        replay("IHP\n.lib sg13g2 mos_tt" + common +
               "X1 out gate 0 0 sg13_lv_nmos w=0.5u l=0.13u ng=1 m=1\n", psp)
        replay("SKY\n.lib sky130 tt\n.options scale=1u" + common +
               "X1 out gate 0 0 sky130_fd_pr__nfet_01v8 l=0.15 w=1\n", bsim)
