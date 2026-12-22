# SPDX-License-Identifier: Apache-2.0
"""Offline checks for the OSDI release archive CLI."""

import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "build_osdi_archive.py"
ARCHIVE = "zams-osdi-bundle-v0.15.2-linux-x86_64.tar.gz"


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
        first = self.build("first", "--verify-reproducible", "--version", "v0.15.2")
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

    def test_manifest_schema_and_payload_digests(self):
        archive = self.build()
        data = (archive.parent / "manifest.json").read_bytes()
        with tarfile.open(archive, "r:gz") as tar:
            self.assertEqual(tar.extractfile("manifest.json").read(), data)
        manifest = json.loads(data)
        entries = manifest.pop("entries")
        self.assertEqual(manifest, {"schema": "zams.osdi-bundle/1", "target": "linux-x86_64",
                                    "version": "v0.15.2"})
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
        self.build("dist", "--version", "v0.15.2/../../escape", error="invalid version")
        notice = self.source / "NOTICE"
        notice.write_bytes(b"")
        self.build(error="empty file")
        notice.unlink()
        self.build(error="expected regular input")
        notice.symlink_to(self.source / "LICENSE")
        self.build(error="expected regular input")
        self.assertFalse((self.root / "dist" / ARCHIVE).exists())


if __name__ == "__main__":
    unittest.main()
