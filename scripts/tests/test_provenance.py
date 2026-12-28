# SPDX-License-Identifier: Apache-2.0
"""Check both sides of the external inventory using isolated, synthetic inputs."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPTS = Path(__file__).resolve().parents[1]
SCRIPT = SCRIPTS / "check_provenance.py"


class ProvenanceTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.sbom = self.root / "pins.json"
        self.entries = []
        self.model = self.add_file("osdi/osdi/model.osdi")

    def add_file(self, name):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"fixture")
        self.entries.append({"path": name, "license": "Apache-2.0", "upstream_source": "fixture",
                             "sha256": hashlib.sha256(b"fixture").hexdigest()})
        return path

    def check(self, *args, code=0, raw=None):
        data = {"schema": "zams.provenance/1", "entries": self.entries}
        self.sbom.write_text(json.dumps(data) if raw is None else raw)
        run = subprocess.run([sys.executable, SCRIPT, "--root", self.root, "--sbom", self.sbom, *args],
                             text=True, capture_output=True, timeout=10)
        self.assertEqual(run.returncode, code, run.stdout + run.stderr)
        return run

    def test_reference_inventory_keeps_every_complete_pin(self):
        entries = json.loads((SCRIPTS / "provenance.json").read_text())["entries"]
        self.assertEqual(len({entry["path"] for entry in entries}), 26)
        self.assertEqual(sum(entry["path"].endswith(".osdi") for entry in entries), 23)
        for entry in entries:
            self.assertRegex(entry["sha256"], "^[0-9a-f]{64}$")
            self.assertTrue(entry["license"] and entry["upstream_source"])

    def test_coverage_counts_distinct_paths_with_identical_bytes(self):
        for name in ("bin/variant.osdi", "pdk_signoff_v045/osdi/model.osdi",
                     "pdk_signoff_v045/decks/flat.mod", "pdk_signoff_v045/pdk_models/a.corner.spice",
                     "openvaf-rt/lib/runtime.so.1"):
            self.add_file(name)
        (self.model.parent / "readme.txt").write_text("outside scope")
        result = json.loads(self.check("--strict", "--json").stdout)
        self.assertEqual((result["verified"], result["total"], result["warnings"]), (6, 6, []))
        self.assertTrue(all(f["verified"] for f in result["files"]))
        self.assertTrue(all(f["sha256"] == f["expected_sha256"] for f in result["files"]))

    def test_warning_and_strict_cover_absent_extra_and_changed_files(self):
        self.model.write_bytes(b"changed")
        self.add_file("pdk_signoff_v045/decks/flat.mod").unlink()
        (self.model.parent / "new.osdi").write_bytes(b"fixture")
        warn = self.check()
        strict = self.check("--strict", code=1)
        self.assertEqual(warn.stderr, strict.stderr)
        self.assertIn("SHA-256 mismatch", warn.stderr)
        self.assertIn("flat.mod: missing file", warn.stderr)
        self.assertIn("new.osdi: unlisted file", warn.stderr)
        self.assertIn("0/3 verified", warn.stdout)
        self.assertEqual(self.model.read_bytes(), b"changed")

    def test_incomplete_metadata_never_passes_strict(self):
        self.entries[0].update(sha256="f4d560668712678", license="NOASSERTION", upstream_source=" ")
        result = self.check("--strict", code=1)
        for message in ("invalid SHA-256 pin", "missing license", "missing upstream_source"):
            self.assertIn(message, result.stderr)

    def test_empty_files_and_missing_inventory_cannot_pass_strict(self):
        self.model.write_bytes(b"")
        self.entries[0]["sha256"] = hashlib.sha256(b"").hexdigest()
        self.assertIn("empty artifact", self.check("--strict", code=1).stderr)
        self.assertIn("invalid SBOM", self.check("--strict", "--sbom", self.root / "absent", code=1).stderr)

    def test_bad_inventory_cannot_silently_hide_artifacts(self):
        original = self.entries[0]
        for entries in ([], [original, original], [None],
                        *[[dict(original, path=name)] for name in (
                            "../model.osdi", "/path", "osdi/../bin/a.osdi", "osdi//a.osdi",
                            "osdi/a\\b.osdi", "outside/a.osdi")]):
            with self.subTest(entries=entries):
                self.entries = entries
                self.assertIn("invalid SBOM", self.check("--strict", code=1).stderr)
        for raw in ('{', '{"entries":[]}', '{"entries":[],"entries":[]}'):
            self.assertIn("invalid SBOM", self.check("--strict", code=1, raw=raw).stderr)

    @unittest.skipUnless(os.name == "posix", "requires links and FIFOs")
    def test_no_follow_and_no_special_file_reads(self):
        self.model.rename(self.root / "source")
        self.model.symlink_to(self.root / "source")
        os.mkfifo(self.model.parent / "pipe.osdi")
        (self.root / "bin").symlink_to(self.model.parent, target_is_directory=True)
        result = json.loads(self.check("--json", "--strict", code=1).stdout)
        self.assertEqual(result["verified"], 0)
        self.assertTrue(all(f["sha256"] is None for f in result["files"]))
        self.assertTrue(any("bin:" in message for message in result["warnings"]))


class IsaWrapperTests(unittest.TestCase):
    def test_forward_help_and_usage_errors_from_another_directory(self):
        target = SCRIPTS.parent / "crates/zams-osdi/pdk/check_osdi_isa.py"
        wrapper = SCRIPTS / "check_osdi_isa_wrapper.py"
        with tempfile.TemporaryDirectory() as work:
            for args in (["--help"], ["--march", "x86-64"], ["--binary", "a file"]):
                with self.subTest(args=args):
                    def invoke(script):
                        run = subprocess.run([sys.executable, script, *args], cwd=work,
                                             capture_output=True, timeout=10)
                        return run.returncode, run.stdout, run.stderr

                    self.assertEqual(invoke(wrapper), invoke(target))
