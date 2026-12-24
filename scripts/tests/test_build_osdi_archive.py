# SPDX-License-Identifier: Apache-2.0
"""Offline checks for the OSDI release archive CLI."""

import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import runpy
import struct
import subprocess
import sys
import tarfile
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "build_osdi_archive.py"
ARCHIVE = "zams-osdi-bundle-v0.23.0-linux-x86_64.tar.gz"


class MachOExportTests(unittest.TestCase):
    def test_arm64_dylib_exports(self):
        parser = SCRIPT.parents[1] / "crates/zams-cli/pdk/osdi_exports.py"
        require_batch = runpy.run_path(str(parser))["require_batch"]

        # One LC_SEGMENT_64 with code and read-only data, followed by LC_SYMTAB.
        commands_size = 72 + 2 * 80 + 24
        header = struct.pack("<8I", 0xfeedfacf, 0x0100000c, 0, 6, 2, commands_size, 0, 0)
        code = len(header) + commands_size
        flag = code + 4
        segment = struct.pack("<II16s4Q4I", 0x19, 72 + 2 * 80, b"__TEXT",
                              0, 4096, 0, flag + 4, 5, 5, 2, 0)

        def section(name, offset, flags):
            return struct.pack("<16s16sQQ5I12x", name, b"__TEXT", offset, 4,
                               offset, 2, 0, 0, flags)

        batch = b"_ZAMS_OSDI_EVAL_BATCH_V1\0"
        strings = b"\0" + batch + b"_ZAMS_OSDI_MX_HOT_V1\0"
        symbols = (struct.pack("<IBBHQ", 1, 0x0f, 1, 0, code)
                   + struct.pack("<IBBHQ", 1 + len(batch), 0x0f, 2, 0, flag))
        table = flag + 4
        symtab = struct.pack("<6I", 2, 24, table, 2, table + len(symbols), len(strings))
        payload = struct.pack("<II", 0xd65f03c0, 1)  # ARM64 ret and the MX_HOT flag
        instructions = 0x80000000  # S_ATTR_PURE_INSTRUCTIONS

        def image(code_flags, flag_flags):
            return (header + segment + section(b"__text", code, code_flags)
                    + section(b"__const", flag, flag_flags) + symtab + payload + symbols + strings)

        dylib = image(instructions, 0)
        require_batch(dylib)

        # Both names remain present, but each must have the right section type.
        with self.assertRaisesRegex(ValueError, "missing export ZAMS_OSDI_EVAL_BATCH_V1"):
            require_batch(image(0, 0))
        with self.assertRaisesRegex(ValueError, "missing export ZAMS_OSDI_MX_HOT_V1"):
            require_batch(image(instructions, instructions))
        with self.assertRaisesRegex(ValueError, "missing export"):
            require_batch(dylib[:-1])


class OsdiArchiveTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.source = self.root / "compiled models"
        self.source.mkdir()
        model = self.source / "bsim4_ecl.osdi"
        subprocess.run(["cc", "-shared", "-fPIC", "-x", "c", "-", "-o", model],
                       input=b"#include <stdint.h>\nconst uint32_t ZAMS_OSDI_MX_HOT_V1 = 1;\nvoid ZAMS_OSDI_EVAL_BATCH_V1(void) {}", check=True)
        self.files = {
            "psp103.osdi": b"PSP103\x00\xff",
            "bsim4_ecl.osdi": model.read_bytes(),
            "bsim3v3.osdi": b"BSIM3\x00",
            "NOTICE": b"Model notices\n",
            "LICENSE": b"Model terms\n",
        }
        for name, data in self.files.items():
            (self.source / name).write_bytes(data)

    def cli(self, *args, error=None):
        result = subprocess.run([sys.executable, SCRIPT, *args], cwd=self.root,
                                capture_output=True, text=True)
        self.assertNotIn("Traceback", result.stderr)
        if error is None:
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0, result.stdout)
            self.assertIn(error, result.stderr)
        return result.stdout

    def build(self, dest="dist", *extra, error=None):
        self.cli("--input-dir", self.source, "--output-dir", dest,
                 "--target", "linux-x86_64", *extra, error=error)
        return self.root / dest / ARCHIVE

    def test_reproducible_bytes_headers_and_receipt(self):
        (self.source / "unrelated.osdi").write_bytes(b"unrelated")
        for name in self.files:
            os.utime(self.source / name, (123, 123))
        first = self.build("first", "--verify-reproducible", "--version", "v0.23.0")
        for name in self.files:
            os.utime(self.source / name, (1700000000, 1700000000))
            (self.source / name).chmod(0o755)
        second = self.build("second")
        data = first.read_bytes()
        self.assertEqual(data, second.read_bytes())
        self.assertEqual(data[:8], b"\x1f\x8b\x08\x00\x00\x00\x00\x00")
        receipt = f"{hashlib.sha256(data).hexdigest()}  {ARCHIVE}\n"
        for archive in (first, second):
            self.assertEqual((archive.parent / (ARCHIVE + ".sha256")).read_bytes(), receipt.encode())
            self.assertEqual(self.cli("--check-bundle", archive), receipt)
        with tarfile.open(first, "r:gz") as tar:
            self.assertEqual(tar.getnames(), sorted([*self.files, "manifest.json"]))
            for m in tar:
                self.assertTrue(m.isfile())
                self.assertEqual((m.mtime, m.uid, m.gid, m.uname, m.gname, m.mode),
                                 (0, 0, 0, "", "", 0o644))
                if m.name in self.files:
                    self.assertEqual(tar.extractfile(m).read(), self.files[m.name])

    def test_release_gate_rejects_divergence_and_cards(self):
        import shutil
        second = self.root / "second"
        shutil.copytree(self.source, second)
        self.build("match", "--second-builder", second)
        model = second / "psp103.osdi"
        model.write_bytes(model.read_bytes()[:-1] + b"!")
        self.build("diverged", "--second-builder", second, error="builder divergence")
        self.assertFalse((self.root / "diverged" / ARCHIVE).exists())
        data = (self.root / "match" / "manifest.json").read_bytes()
        for value in (None, "GPL-3.0-only", "ECL-2.0"):
            manifest = json.loads(data)
            entry = manifest["entries"][0]
            if value is None:
                del entry["license"]
            else:
                entry["license"] = value
            encoded = (json.dumps(manifest, sort_keys=True, indent=2) + "\n").encode()
            self.cli("--check-bundle", self.repack({**self.files, "manifest.json": encoded}),
                     error="manifest mismatch")
        for name, card in (
            ("NOTICE", b"  .MoDel secret nmos"), ("LICENSE", b".LIB tt"),
            ("NOTICE", b"text\x1c.model x"), ("LICENSE", b"text\x1f.lib tt"),
            ("NOTICE", "text\u200b.model x".encode()), ("LICENSE", "text\u200b.lib tt".encode()),
        ):
            path = self.source / name
            path.write_bytes(self.files[name] + card)
            self.build("cards", error="prohibited SPICE card")
            self.cli("--check-bundle", self.repack({**self.files, name: path.read_bytes(),
                                                    "manifest.json": data}), error="prohibited")
            path.write_bytes(self.files[name])

    def test_manifest_schema_and_payload_digests(self):
        archive = self.build()
        data = (archive.parent / "manifest.json").read_bytes()
        with tarfile.open(archive, "r:gz") as tar:
            self.assertEqual(tar.extractfile("manifest.json").read(), data)
        manifest = json.loads(data)
        entries = manifest.pop("entries")
        self.assertEqual(manifest, {"schema": "zams.osdi-bundle/1", "target": "linux-x86_64",
                                    "version": "v0.23.0"})
        self.assertEqual([e["name"] for e in entries], sorted(self.files))
        for item in entries:
            self.assertEqual(set(item), {"name", "size_bytes", "sha256", "license", "upstream_source"})
            data = self.files[item["name"]]
            self.assertEqual(item["size_bytes"], len(data))
            self.assertEqual(item["sha256"], hashlib.sha256(data).hexdigest())
            self.assertTrue(item["license"].strip())
            self.assertTrue(item["upstream_source"].strip())

    def repack(self, files, extra=None, *, mtime=0, reverse=False):
        # No adjacent receipt. Only the embedded manifest can detect changed bytes.
        path = self.root / ARCHIVE
        with path.open("wb") as raw, gzip.GzipFile(
            filename="", mode="wb", fileobj=raw, mtime=mtime
        ) as compressed, tarfile.open(
            fileobj=compressed, mode="w", format=tarfile.USTAR_FORMAT
        ) as tar:
            for name, data in sorted(files.items(), reverse=reverse):
                member = tarfile.TarInfo(name)
                member.size = len(data)
                tar.addfile(member, io.BytesIO(data))
            if extra:
                tar.addfile(extra)
        return path

    def test_rejects_changed_payload_even_with_same_size(self):
        archive = self.build()
        files = {**self.files, "manifest.json": (archive.parent / "manifest.json").read_bytes()}
        self.cli("--check-bundle", self.repack(files))
        for name, data in self.files.items():
            with self.subTest(name=name):
                changed = {**files, name: bytes([data[0] ^ 1]) + data[1:]}
                self.cli("--check-bundle", self.repack(changed), error="manifest mismatch")

    def test_batch_export_required_even_with_matching_digests(self):
        name = "bsim4_ecl.osdi"
        symbol = "ZAMS_OSDI_EVAL_BATCH_V1"
        manifest = json.loads((self.build().parent / "manifest.json").read_bytes())
        # A data string and a similarly named function must not count as an export.
        subprocess.run(["cc", "-shared", "-fPIC", "-x", "c", "-", "-o", self.source / name],
                       input=f'char hint[] = "{symbol}"; void {symbol}_old(void) {{}}'.encode(),
                       check=True)
        data = (self.source / name).read_bytes()
        digest = hashlib.sha256(data).hexdigest()
        self.build(error=symbol)
        entry = next(e for e in manifest["entries"] if e["name"] == name)
        entry.update(sha256=digest, size_bytes=len(data))
        encoded = (json.dumps(manifest, sort_keys=True, indent=2) + "\n").encode()
        archive = self.repack({**self.files, name: data, "manifest.json": encoded})
        self.cli("--check-bundle", archive, error=symbol)

        (self.root / "osdi").mkdir()
        (self.root / "osdi" / name).write_bytes(data)
        (self.root / "pdk_manifest.json").write_text(json.dumps({"osdi_libraries": [
            {"file": name, "sha256": digest, "descriptors": [{"name": "bsim4_ecl"}]}
        ]}))
        verify = SCRIPT.parents[1] / "crates/zams-cli/pdk/verify_manifest.py"
        result = subprocess.run([sys.executable, verify, self.root, name],
                                capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(symbol, result.stderr)

    def test_rejects_invalid_manifest(self):
        data = (self.build().parent / "manifest.json").read_bytes()
        for key, value, error in (
            ("schema", "wrong", "invalid manifest schema"),
            ("version", 14, "invalid version"),
            ("target", "../bad", "invalid target"),
            ("target", "linux-aarch64", "does not match archive name"),
            ("entries", [], "manifest mismatch"),
            ("entries", json.loads(data)["entries"][::-1], "manifest mismatch"),
        ):
            with self.subTest(key=key, value=value):
                bad = {**json.loads(data), key: value}
                encoded = (json.dumps(bad, sort_keys=True, indent=2) + "\n").encode()
                path = self.repack({**self.files, "manifest.json": encoded})
                self.cli("--check-bundle", path, error=error)

    def test_rejects_non_reproducible_headers_and_order(self):
        data = (self.build().parent / "manifest.json").read_bytes()
        files = {**self.files, "manifest.json": data}
        self.cli("--check-bundle", self.repack(files, mtime=1), error="gzip timestamp")
        self.cli("--check-bundle", self.repack(files, reverse=True), error="unsorted")
        del files["psp103.osdi"]
        member = tarfile.TarInfo("psp103.osdi")
        member.uid = 1000
        self.cli("--check-bundle", self.repack(files, member), error="tar metadata")

    def test_rejects_traversal_duplicates_and_links(self):
        data = (self.build().parent / "manifest.json").read_bytes()
        files = {**self.files, "manifest.json": data}
        for name in ("../escape", "/absolute", "nested/../escape", r"..\escape", "manifest.json"):
            with self.subTest(name=name):
                path = self.repack(files, tarfile.TarInfo(name))
                self.cli("--check-bundle", path, error="unsafe")
        del files["psp103.osdi"]
        self.cli("--check-bundle", self.repack(files), error="missing members")
        for kind in (tarfile.SYMTYPE, tarfile.LNKTYPE):
            link = tarfile.TarInfo("psp103.osdi")
            link.type = kind
            link.linkname = "../escape"
            self.cli("--check-bundle", self.repack(files, link), error="unsafe")

    def test_rejects_wrong_receipt_and_truncated_gzip(self):
        archive = self.build()
        (archive.parent / (ARCHIVE + ".sha256")).write_text("0" * 64 + f"  {ARCHIVE}\n")
        self.cli("--check-bundle", archive, error="receipt mismatch")
        truncated = self.root / ARCHIVE
        truncated.write_bytes(archive.read_bytes()[:-4])
        self.cli("--check-bundle", truncated, error="end-of-stream")

    def test_rejects_invalid_inputs(self):
        self.build("dist", "--target", "../escape", error="invalid target")
        self.build("dist", "--version", "v0.23.0/../../escape", error="invalid version")
        notice = self.source / "NOTICE"
        notice.write_bytes(b"")
        self.build(error="empty file")
        notice.unlink()
        self.build(error="expected regular input")
        notice.symlink_to(self.source / "LICENSE")
        self.build(error="expected regular input")
        self.assertFalse((self.root / "dist" / ARCHIVE).exists())


class ReleaseInputTests(unittest.TestCase):
    def setUp(self):
        self.release = runpy.run_path(str(SCRIPT.with_name("osdi_release.py")))

    def test_native_loader_metadata(self):
        pe = bytearray(512)
        struct.pack_into("<I", pe, 60, 64)
        struct.pack_into("<4sHHI8xHH", pe, 64, b"PE\0\0", 0x8664, 1, 123, 240, 0x2000)
        struct.pack_into("<H", pe, 88, 0x20b)
        struct.pack_into("<II", pe, 88+112+6*8, 4096, 56)
        struct.pack_into("<III", pe, 88+240+12, 4096, 56, 400)
        for pos in (404, 432):
            struct.pack_into("<II", pe, pos, 123, 456)
        self.release["normalize_pe"](pe)
        self.assertEqual(struct.unpack_from("<I", pe, 72)[0], 0)
        for pos in (404, 432):
            self.assertEqual(struct.unpack_from("<II", pe, pos), (0, 456))
        macho = bytearray(struct.pack("<10I16s", 0xfeedfacf, 0x0100000c, 0, 6, 1, 24,
                                      0, 0, 0x1b, 24, b"nonzero UUID"))
        self.release["normalize_macho"](macho)
        self.assertEqual(macho[40:], bytes(16))

    def test_all_inputs_require_distinct_compiler_pins(self):
        verify = self.release["verify"]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "inputs"
            pins = Path(tmp) / "pins"
            verify.__globals__["PINS"] = pins
            for target in self.release["TARGETS"]:
                files = self.release["required"](target)
                if target == "windows-x86_64":
                    files.add("bin/libstdc++-6.dll")
                if target == "aarch64-apple-darwin":
                    files.add("lib/libLLVM.dylib")
                files.add("bsim3v3/model.include")
                files.add("ihp_sg13g2/psp103/PSP103_module.include")
                rows = []
                for name in sorted(files):
                    path = root / name
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_text(name)
                    digest = hashlib.sha256(path.read_bytes()).hexdigest()
                    key = self.release["pin_name"](name, target)
                    if name.startswith("bin/") and target != "linux-x86_64":
                        self.assertTrue(key.startswith(target + "/"))
                    rows.append(f"{digest}  {key}\n")
                pins.write_text("".join(rows[1:]))
                pins.with_name("osdi-release-inputs.sha256").write_text(rows[0])
                verify(root, target)
                for name in files:
                    path = root / name
                    path.write_text(name + "changed")
                    with self.assertRaisesRegex(ValueError, "unapproved release input"):
                        verify(root, target)
                    path.unlink()
                    with self.assertRaisesRegex(ValueError, "missing release inputs"):
                        verify(root, target)
                    path.write_text(name)
                for name in files:
                    (root / name).unlink()


if __name__ == "__main__":
    unittest.main()
