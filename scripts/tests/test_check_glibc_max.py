# SPDX-License-Identifier: Apache-2.0
"""Build real ELF fixtures with the native Linux linker. Never execute them."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "check_glibc_max.py"


@unittest.skipUnless(sys.platform == "linux", "requires Linux ELF and GNU binutils")
class GlibcTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def compile(self, name, *flags, source="int main(void) { return 0; }"):
        path = self.root / name
        subprocess.run(["cc", "-x", "c", "-", *flags, "-o", path],
                       input=source, text=True, check=True)
        return path

    def check(self, *files, error=None):
        result = subprocess.run([sys.executable, SCRIPT, *files], capture_output=True, text=True)
        if error is None:
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(error, result.stderr)

    def model(self, version):
        script = self.root / "versions"
        script.write_text(f"GLIBC_{version} {{ global: main; }};")
        return self.compile("model.osdi", "-shared", "-fPIC", f"-Wl,--version-script={script}")

    def test_numeric_limit_and_multiple_files(self):
        # Skip the host CRT's __libc_start_main, which may need GLIBC_2.34.
        exe = self.compile("zams", "-nostartfiles", "-Wl,-e,main",
                           source='#include <stdio.h>\nint main(void) { return puts("ok"); }')
        for version in ("2.2.5", "2.9", "2.17", "2.28"):
            self.check(exe, self.model(version))
        for version in ("2.28.1", "2.29", "2.32", "2.34", "2.35", "2.39", "2.100", "3.0", "PRIVATE"):
            with self.subTest(version=version):
                self.check(exe, self.model(version), error=f"GLIBC_{version}")

    def test_dynamic_linkage(self):
        model = self.compile("openvaf.osdi", "-shared", "-fPIC", "-nostdlib")
        self.check(model)
        self.check(model.rename(self.root / "zams"), error="PT_INTERP")
        self.check(self.compile("static", "-static", "-nostdlib", "-Wl,-e,main"), error="static")
        self.check(self.compile("musl", "-Wl,--dynamic-linker=/lib/ld-musl-x86_64.so.1"),
                   error="musl")
        self.check(self.compile("pie.osdi", "-fPIE", "-pie", "-nostartfiles", "-Wl,-e,main",
                                source='#include <stdio.h>\nint main(void) { return puts("ok"); }'),
                   error="dlopen")

    def test_imported_version(self):
        # Link against a fixture exporting main@GLIBC_2.39. The consumer has
        # the version in .gnu.version_r, just like a real glibc dependency.
        provider = self.model("2.39")
        consumer = self.compile("consumer.osdi", "-shared", "-fPIC", "-x", "none", provider,
                                source="extern int main(void); int use(void) { return main(); }")
        self.check(consumer, error="GLIBC_2.39")

    def test_bad_inputs(self):
        self.check(error="required")
        self.check(self.root / "missing", error="missing")
        bad = self.root / "fake.osdi"
        bad.write_bytes(b"not an ELF")
        self.check(bad, error="fake.osdi")
