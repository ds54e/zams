# SPDX-License-Identifier: Apache-2.0
"""Offline regression tests. OPENVAF_BIN enables the real synthetic build."""
import hashlib
import io
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import Mock, patch

import build
import parity


class Builder(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="bsim3-test-")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.pin = self.root / "PIN.json"
        files = {"LICENSE": "Synthetic test only", "NOTICE": "Resistor fixture"}
        versions = {"bsim3v32": "3.2.4", "bsim3v3": "3.3.0"}
        for n in versions:
            files[f"{n}/resistance.inc"] = "parameter real r=1e3;"
            files[f"{n}/{n}.va"] = f"""`include "disciplines.vams"
module {n}(d,g,s,b);
  inout d,g,s,b;
  electrical d,g,s,b;
  `include "resistance.inc"
  (* units="A" *) real id;
  analog begin
    id = V(d,s)/r;
    I(d,s) <+ id;
  end
endmodule
"""
        hashes = {}
        for name, text in files.items():
            path = self.root / name
            path.parent.mkdir(exist_ok=True)
            path.write_text(text)
            hashes[name] = hashlib.sha256(path.read_bytes()).hexdigest()
        self.pin.write_text(json.dumps(dict(repository="fixture", commit="a"*40,
                                            versions=versions, files=hashes)))

    def build_va(self, *args, compiler="false"):
        env = dict(os.environ, OPENVAF_BIN=compiler, ZAMS_OSDI_DIR=str(self.root))
        return subprocess.run([build.HERE / "build.sh", "--offline", "--va-pin", self.pin, *args],
                              env=env, cwd=self.root, text=True, capture_output=True)

    def test_bad_cache_never_downloads(self):
        with patch("urllib.request.urlopen") as fetch:
            with self.assertRaisesRegex(ValueError, "cache miss"):
                build.archive_bytes(self.root, True)
            (self.root / build.PIN["archive"]).write_bytes(b"corrupt")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                build.archive_bytes(self.root, False)
            fetch.assert_not_called()

    def test_pins_agree_with_workspace(self):
        sums = (build.ROOT / "scripts/osdi-inputs.sha256").read_text()
        for key, path in [("sha256", "tarballs/" + build.PIN["archive"]), ("osdi.h", "osdi.h")]:
            self.assertIn(f"{build.PIN[key]}  {path}\n", sums)
        self.assertRegex(build.PIN["commit"], r"^[0-9a-f]{40}$")

    def test_native_checks_both_licenses(self):
        archive = Mock()
        archive.getmember.side_effect = lambda name: Mock(path=name)

        def contents(member):
            if member.path.endswith("bsim3/B3TERMS_OF_USE"):
                return io.BytesIO(b"changed terms")
            return io.BytesIO(b"BSIM3v3.2.4")

        archive.extractfile.side_effect = contents
        valid = hashlib.sha256(b"BSIM3v3.2.4").hexdigest()
        with patch.dict(build.PIN, {"COPYING": valid, "B3TERMS_OF_USE": valid}):
            with self.assertRaisesRegex(ValueError, "bsim3/B3TERMS_OF_USE"):
                build.sources(archive)

    def test_license_include_and_source_verified_before_compile(self):
        for name in ("LICENSE", "NOTICE", "bsim3v3/resistance.inc", "bsim3v32/bsim3v32.va"):
            with self.subTest(name=name):
                path = self.root / name
                original = path.read_bytes()
                path.write_bytes(original + b"!")
                result = self.build_va()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("SHA-256 mismatch for " + name, result.stderr)
                path.write_bytes(original)
        self.assertFalse((self.root / "osdi").exists())

    def test_compiler_failure_publishes_neither_model(self):
        compiler = self.root / "failing compiler"
        compiler.write_text('#!/bin/sh\n[ "$4" = bsim3v32.osdi ] || exit 7\necho first > "$4"\n')
        compiler.chmod(0o755)
        result = self.build_va(compiler=str(compiler))
        self.assertIn("exit status 7", result.stderr)
        self.assertFalse((self.root / "osdi").exists())

    @unittest.skipUnless(os.environ.get("OPENVAF_BIN"), "set OPENVAF_BIN for synthetic OSDI")
    def test_openvaf_pair_reproducible(self):
        first, second = self.root / "osdi", self.root / "other output"
        for args in ((), ("--out-dir", second)):
            result = self.build_va(*args, compiler=os.environ["OPENVAF_BIN"])
            self.assertEqual(result.returncode, 0, result.stderr)
        for name in build.MODELS:
            filename = name + ".osdi"
            data = (first / filename).read_bytes()
            self.assertEqual(data, (second / filename).read_bytes())
            self.assertEqual(hashlib.sha256(data).hexdigest(),
                             (first / (filename + ".sha256")).read_text().strip())
        self.assertEqual((second / "LICENSES/bsim3/LICENSE").read_text(), "Synthetic test only")


class Comparisons(unittest.TestCase):
    def test_single_ulp_and_signed_zero(self):
        for a, b in [(1., math.nextafter(1., 2.)), (0., -0.)]:
            with self.assertRaisesRegex(ValueError, "bit mismatch"):
                parity.same_bits([(1., a)], [(1., b)])

    def test_missing_and_invalid_samples(self):
        for rows in ([], [(1,)], [(1, math.nan)], [(1, math.inf)], [(1, 2), (1, 3)]):
            with self.assertRaises(ValueError):
                parity.table(rows, 2)
        with self.assertRaises(ValueError):
            parity.check_grid([(1, 2)], [1, 2])
        with self.assertRaises(ValueError):
            parity.compare("thermal", [0.], [1e-24], 0.)

    def test_transient_alignment(self):
        wave = [(0., 0.), (0.25, 1.), (1., 0.)]
        self.assertEqual(parity.interpolate(wave, [0.125, 0.25, 1.]), [0.5, 1., 0.])
        with self.assertRaises(ValueError):
            parity.interpolate(wave, [0., 1.1])

    def test_flat_noise_cannot_pass_as_flicker(self):
        flat = ([(1., 1e-24)], [(1., 1e-12)])
        with patch.object(parity, "measure", return_value=flat), patch("builtins.print"):
            with self.assertRaisesRegex(ValueError, "missing flicker noise"):
                parity.check_noise(None, None, "synthetic", 2)


if __name__ == "__main__":
    unittest.main()
