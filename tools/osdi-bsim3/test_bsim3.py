# SPDX-License-Identifier: Apache-2.0
"""Offline regression tests. OPENVAF_BIN enables the real synthetic build."""
import hashlib
import io
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import Mock, patch

import build
import parity
import prepare
import sky130


class Builder(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not os.environ.get("WORK"):
            tmp = tempfile.TemporaryDirectory(prefix="bsim3-work-")
            cls.addClassCleanup(tmp.cleanup)
            env = patch.dict(os.environ, WORK=tmp.name)
            env.start()
            cls.addClassCleanup(env.stop)

    def setUp(self):
        tmp = tempfile.TemporaryDirectory(dir=build.workspace(), prefix="bsim3-test-")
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
        env = dict(os.environ, OPENVAF_BIN=compiler, WORK=str(self.root))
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
        compiler.write_text('#!/bin/sh\nwhile [ "$1" != -o ]; do shift; done\n'
                            '[ "$2" = bsim3v32.osdi ] || exit 7\necho first > "$2"\n')
        compiler.chmod(0o755)
        digest = hashlib.sha256(compiler.read_bytes()).hexdigest()
        with patch.dict(build.PIN["openvaf-r"], sha256=digest), \
                patch.dict(os.environ, WORK=str(self.root), OPENVAF_BIN=str(compiler),
                           OPENVAF_RUNTIME=""), \
                patch.object(sys, "argv", ["build", "--va-pin", str(self.pin)]):
            with self.assertRaises(subprocess.CalledProcessError) as error:
                build.main()
        self.assertEqual(error.exception.returncode, 7)
        self.assertFalse((self.root / "osdi").exists())

    def test_workspace_rejects_checkout_and_output_escapes(self):
        for root in ("", str(build.ROOT), str(build.HERE), str(build.ROOT.parent)):
            with patch.dict(os.environ, WORK=root), self.assertRaisesRegex(ValueError, "WORK"):
                build.workspace()
        (self.root / "link").symlink_to(build.ROOT)
        for option, path in [("--out-dir", "../outside"), ("--cache-dir", "link"),
                             ("--out-dir", "link/a")]:
            result = self.build_va(option, path)
            self.assertIn("outside WORK", result.stderr)
        (self.root / "osdi").mkdir()
        (self.root / "osdi/LICENSES").symlink_to(build.ROOT)
        self.assertIn("outside WORK", self.build_va().stderr)

    def test_rejects_unpinned_compilers(self):
        with patch.dict(os.environ, CC="false"), self.assertRaisesRegex(ValueError, "SHA-256"):
            build.native_compiler(self.root)
        self.assertIn("SHA-256", self.build_va().stderr)

    def test_symbol_and_architecture_gate(self):
        header = "file format elf64-x86-64\narchitecture: i386:x86-64,"
        for bad in ("_ZGVbN2v_exp@GLIBC_2.22", "__pow_finite@@GLIBC_2.15"):
            with patch("subprocess.check_output", side_effect=[header, "OSDI_DESCRIPTORS", bad]):
                with self.assertRaisesRegex(ValueError, "symbols"):
                    build.audit(self.root / "lib")
        with patch("subprocess.check_output", return_value="file format elf64-aarch64"):
            with self.assertRaisesRegex(ValueError, "x86-64"):
                build.audit(self.root / "lib")
        with patch("subprocess.check_output",
                   side_effect=[header, "OSDI_DESCRIPTORS", "", "  ab: vaddsd %xmm0,%xmm1"]):
            with self.assertRaisesRegex(ValueError, "non-baseline"):
                build.audit(self.root / "lib")

    def test_native_pair_reproducible(self):
        archive = build.workspace() / "tarballs" / build.PIN["archive"]
        if not archive.is_file():
            self.skipTest("seed $WORK/tarballs for the pinned native build")
        for location in ("first", "independent build"):
            work = self.root / location
            (work / "tarballs").mkdir(parents=True)
            shutil.copyfile(archive, work / "tarballs" / archive.name)
            env = dict(os.environ, WORK=str(work), CFLAGS="-ffast-math", TMPDIR="unused",
                       CPATH="unused", LDFLAGS="-invalid", SOURCE_DATE_EPOCH="987")
            subprocess.run([build.HERE / "build.sh", "--offline"], check=True, env=env,
                           cwd=work, stdout=subprocess.PIPE)
            for name, spec in build.MODELS.items():
                lib = work / "osdi" / (name + ".osdi")
                self.assertEqual(hashlib.sha256(lib.read_bytes()).hexdigest(), spec["sha256"])
                self.assertEqual(lib.with_suffix(".osdi.sha256").read_text().strip(), spec["sha256"])
                self.assertEqual(lib.stat().st_mtime_ns, 0)
                self.assertNotIn(bytes(str(work), "utf-8"), lib.read_bytes())
            terms = work / "osdi/LICENSES/bsim3/B3TERMS_OF_USE"
            self.assertEqual(hashlib.sha256(terms.read_bytes()).hexdigest(),
                             build.PIN["B3TERMS_OF_USE"])
            self.assertEqual(sorted(p.name for p in work.iterdir()), ["osdi", "tarballs"])

    def test_patch_and_terminal_charge_metadata(self):
        table = 'IOP("w", W, IF_REAL) IFparm BSIM3mPTable IOP("version", V, IF_STRING)'
        v32 = "\n".join(prepare.parameters(table, True))
        self.assertIn('"version"', v32)
        self.assertIn("PARA_KIND_MODEL|PARA_TY_STR", v32)
        self.assertNotIn('"version"', "\n".join(prepare.parameters(table, False)))
        for terminal in "dgsb":
            self.assertIn(f'"q{terminal}_terminal"', v32)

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
    def test_sky130_threshold_and_invalid_data(self):
        for key in sky130.OBS:
            floor = 1e-15 if key.startswith("I") else 1e-18
            self.assertTrue(sky130.comparison(key, floor, 0.)["passed"])
            self.assertFalse(sky130.comparison(key, math.nextafter(floor, math.inf), 0.)["passed"])
            self.assertTrue(sky130.comparison(key, -1.005, -1.)["passed"])
            self.assertFalse(sky130.comparison(key, -1.00501, -1.)["passed"])
            with self.assertRaises(ValueError):
                sky130.comparison(key, math.nan, 0.)

    def test_sky130_bin_matrix(self):
        line = "+ lmin = 1.49e-7 lmax = 1.51e-7 wmin = 1.39e-7 wmax = 1.41e-7"
        cases = list(sky130.cases(line))
        self.assertEqual(len(cases), 34)
        for key in sky130.BOUNDS:
            indices = [index for index, _, label, *_ in cases if label.startswith(key)]
            self.assertEqual(indices, [0, 0, 0, None])
        self.assertEqual(sky130.PIN["revision"], "manifest-freeze-v0.1")
        with patch.object(Path, "read_bytes", return_value=b"wrong release"):
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                sky130.cards(Path("."))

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
