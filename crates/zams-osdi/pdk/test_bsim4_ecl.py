# SPDX-License-Identifier: Apache-2.0 OR MIT
"""Build the adapter and its independent AC oracle for the Rust unit tests."""
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

if __package__:
    from . import prepare_bsim4_ecl as builder
else:
    import prepare_bsim4_ecl as builder


@unittest.skipIf(os.name == "nt", "cc -M requires GCC or Clang")
class ProvenanceTests(unittest.TestCase):
    def test_check_takes_no_output_and_preserves_build_arguments(self):
        with mock.patch.dict(os.environ, ZAMS_OSDI_DIR="inputs"):
            args = builder.parse_args(["--provenance-check"])
            self.assertEqual((args.bundle, args.output), (Path("inputs"), None))
            args = builder.parse_args(["--provenance-check", "other"])
            self.assertEqual((args.bundle, args.output), (Path("other"), None))
            args = builder.parse_args(["out.osdi"])
            self.assertEqual((args.bundle, args.output), (Path("inputs"), Path("out.osdi")))
            with mock.patch("sys.stderr"), self.assertRaises(SystemExit):
                builder.parse_args(["--provenance-check", "inputs", "out.osdi"])

    def test_adapter_and_abi_pins(self):
        names = builder.ADAPTER | builder.AX_ADAPTER
        abi = builder.HERE.parent / "tests/osdi_mock/osdi_0_4.h"
        builder.checked(abi.read_bytes(), builder.ABI)
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            for name in names:
                (tmp / name).write_bytes((builder.HERE / name).read_bytes())
            builder.check_inventory(tmp, names, builder.ADAPTER_SHA256)
            (tmp / "bsim4_ecl_shim.h").write_text("/* changed */")
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                builder.check_inventory(tmp, names, builder.ADAPTER_SHA256)

    def test_sources_checks_archive_before_opening_members(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "tarballs").mkdir()
            (root / "tarballs/ngspice-47.tar.gz").write_bytes(b"changed")
            with mock.patch.object(builder.tarfile, "open") as unpack:
                with self.assertRaisesRegex(ValueError, "SHA-256 mismatch, expected " + builder.ARCHIVE):
                    builder.sources(root)
                unpack.assert_not_called()

    def test_system_header_probe_ignores_compiler_path_overrides(self):
        overrides = dict.fromkeys(("CPATH", "C_INCLUDE_PATH", "LIBRARY_PATH", "COMPILER_PATH",
                                   "GCC_EXEC_PREFIX", "DEPENDENCIES_OUTPUT", "SUNPRO_DEPENDENCIES"),
                                  "/untrusted")
        with mock.patch.dict(os.environ, overrides), \
                mock.patch.object(subprocess, "check_output", return_value="model:\n") as probe:
            builder.system_headers(["cc"], Path.cwd())
            self.assertGreaterEqual(probe.call_count, 3)  # cc -M and both -print-file-name lookups
            for call in probe.call_args_list:
                self.assertTrue(overrides.keys().isdisjoint(call.kwargs["env"]), call.args)

    def test_cc_dependencies_reject_shadow_and_forced_headers(self):
        with tempfile.TemporaryDirectory(prefix="cc #1 ") as directory:
            root = Path(directory).resolve()
            tmp = root / "generated"
            tmp.mkdir()
            source = root / "bsim4_ecl_osdi.c"
            source.write_text('#include "osdi.h"\n#include <math.h>\n')
            abi = tmp / "osdi.h"
            abi.write_text("#include <stdint.h>\n")
            expected = {source, abi}
            cc = builder.cc_command([])
            with mock.patch.object(builder, "HERE", root):
                self.assertGreater(builder.check_dependencies(cc, tmp, expected), 0)
                (root / "osdi.h").write_text("/* unexpected local shadow */")
                with self.assertRaisesRegex(ValueError, "unexpected .*osdi.h"):
                    builder.check_dependencies(cc, tmp, expected)
                (root / "osdi.h").unlink()
                canary = root / "canary.h"
                canary.touch()
                with self.assertRaisesRegex(ValueError, "unexpected .*canary.h"):
                    builder.check_dependencies([*cc, "-include", canary], tmp, expected)
                (root / "math.h").write_text("#include_next <math.h>\n")
                with mock.patch.dict(os.environ, CPATH=str(root)), \
                        self.assertRaisesRegex(ValueError, "unexpected .*math.h"):
                    builder.check_dependencies(cc, tmp, expected)


@unittest.skipIf(os.name == "nt", "C11 compiler flags")
class DeterministicMathTests(unittest.TestCase):
    def test_exp_log_accuracy_and_packed_bits(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            builder.math_tables(tmp)
            exe = tmp / "check-math"
            subprocess.run([os.getenv("CC", "cc"), "-std=c11", "-O3", "-ffp-contract=off",
                            "-I", tmp, builder.HERE / "bsim4_ecl_math_test.c", "-lm", "-o", exe],
                           check=True)
            subprocess.run([exe], check=True)


@unittest.skipIf(os.name == "nt", "ELF compiler flags")
class MarchTests(unittest.TestCase):
    def test_explicit_march(self):
        for machine, march in (("x86_64", "x86-64"), ("amd64", "x86-64-v3"),
                               ("x86_64", "x86-64-v4"), ("amd64", "native"),
                               ("aarch64", "armv8-a"), ("arm64", "armv8-a")):
            with self.subTest(machine=machine, march=march), \
                    mock.patch.object(builder.platform, "machine", return_value=machine), \
                    mock.patch.object(builder, "host_march") as detect:
                args = builder.parse_args(["--march", march, "bundle", "model.osdi"])
                flags = builder.compiler_flags(args.march)
                self.assertEqual([f for f in flags if f.startswith("-march=")], [f"-march={march}"])
                self.assertIn("-ffp-contract=off", flags)
                detect.assert_not_called()

    def test_explicit_simd(self):
        with mock.patch.object(builder.platform, "machine", return_value="x86_64"):
            for extra in ([], ["--simd"], ["--no-simd"]):
                args = builder.parse_args(["--march", "x86-64", *extra, "bundle", "model.osdi"])
                flags = builder.compiler_flags(args.march, simd=args.simd)
                self.assertEqual("-DBSIM4_ENABLE_SIMD" in flags, "--no-simd" not in extra)
                self.assertEqual("-DBSIM4_AX_SCALAR" in flags, "--no-simd" in extra)
                self.assertIn("-march=x86-64", flags)
                self.assertIn("-mno-popcnt", flags)
                self.assertIn("-ffp-contract=off", flags)
        with mock.patch.object(builder.platform, "machine", return_value="aarch64"):
            with mock.patch("sys.stderr"), self.assertRaises(SystemExit):
                builder.parse_args(["--simd", "bundle", "model.osdi"])
            with self.assertRaisesRegex(ValueError, "--simd"):
                builder.compiler_flags(None, simd=True)

    def test_local_x86_detects_host(self):
        # The standalone parity executable still needs a host check.
        flags = ("flags: cx16 lahf_lm popcnt pni ssse3 sse4_1 sse4_2 "
                 "avx avx2 bmi1 bmi2 f16c fma abm movbe xsave\n")
        for missing in ("", "avx2", "fma", "bmi2", "xsave"):
            with self.subTest(missing=missing), mock.patch.object(
                    Path, "read_text", return_value=flags + flags.replace(missing, "")):
                self.assertEqual(builder.host_march(), "x86-64" if missing else "x86-64-v3")

    def test_strict_flags_are_independent_of_build_host(self):
        with mock.patch.object(builder.platform, "machine", return_value="x86_64"), \
                mock.patch.object(builder.platform, "system", return_value="Linux"), \
                mock.patch.object(builder, "host_march") as detect:
            for march, define in (("x86-64-v3", "BSIM4_AX_AVX2_ONLY"), ("x86-64-v2", "BSIM4_AX_SCALAR")):
                args = builder.parse_args(["--march", march, "bundle", "model.osdi"])
                self.assertEqual(builder.compiler_flags(args.march), [
                    "-O2", "-march=" + march, "-fno-fast-math", "-ffp-contract=off", "-D" + define])
            self.assertEqual(builder.compiler_flags(None), builder.compiler_flags("x86-64-v3"))
            self.assertIn("-DBSIM4_AX_SCALAR", builder.compiler_flags(None, simd=False))
            with self.assertRaisesRegex(ValueError, "--simd"):
                builder.compiler_flags("x86-64-v2", simd=True)
            detect.assert_not_called()

    @unittest.skipUnless(sys.platform == "linux" and builder.platform.machine() == "x86_64", "x86-64 ELF")
    def test_default_build_audits_and_binds_both_images(self):
        # Exercise the real compiler and checker without a PDK or executing
        # the generated code. This expression can contract on v3.
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            (tmp / "check_osdi_isa.py").write_bytes((builder.HERE / "check_osdi_isa.py").read_bytes())
            (tmp / "bsim4_ecl_osdi.c").write_text("""
                #if defined(__FAST_MATH__) || defined(__AVX512F__)
                #error unexpected compiler flags
                #endif
                double OSDI_eval(double a, double b, double c) { return a*b+c; }
            """)
            output = tmp / "bsim4_ecl.osdi"
            fast = tmp / "bsim4_ecl.x86-64-v3.osdi"
            with mock.patch.object(builder, "HERE", tmp):
                builder.build_images(tmp, output, None, None)
            digest = hashlib.sha256(fast.read_bytes()).hexdigest().encode()
            self.assertTrue(output.read_bytes().endswith(b"\0bsim4-ecl-x86-64-v3:" + digest))
            self.assertNotEqual(output.read_bytes()[:fast.stat().st_size], fast.read_bytes())

    def test_failed_second_audit_preserves_both_installed_images(self):
        with tempfile.TemporaryDirectory() as directory, \
                mock.patch.object(builder.platform, "machine", return_value="x86_64"), \
                mock.patch.object(builder.platform, "system", return_value="Linux"):
            tmp = Path(directory)
            output = tmp / "old.osdi"
            fast = tmp / "old.x86-64-v3.osdi"
            for target in (output, fast):
                target.write_bytes(b"old")
            with mock.patch.object(subprocess, "run", side_effect=[None, None, None, ValueError]) as run:
                with self.assertRaises(ValueError):
                    builder.build_images(tmp, output, None, None)
            self.assertEqual([call.args[0][-3:-1] for call in run.call_args_list[1::2]],
                             [["--baseline", "x86-64-v3"], ["--baseline", "x86-64-v2"]])
            for target in (output, fast):
                self.assertEqual(target.read_bytes(), b"old")

    def test_reject_invalid_march(self):
        for machine, march in (("x86_64", "armv8-a"), ("aarch64", "x86-64"),
                               ("aarch64", "x86-64-v3"), ("x86_64", "x86-64-v5"),
                               ("riscv64", "armv8-a")):
            with self.subTest(machine=machine, march=march), \
                    mock.patch.object(builder.platform, "machine", return_value=machine):
                with mock.patch("sys.stderr"), self.assertRaises(SystemExit) as error:
                    builder.parse_args(["--march", march, "bundle", "model.osdi"])
                self.assertEqual(error.exception.code, 2)
                with self.assertRaisesRegex(ValueError, "--march"):
                    builder.compiler_flags(march)


def check_opvars(header):
    # Lock the complete pre-annotation slot order, including the noise tail.
    existing = """
        gmbs gm gds vdsat vth id ibd ibs gbd gbs isub igidl igisl igs igd igb igcs igcd
        vbs vgs vds cgg cgs cgd cbg cbd cbs cdg cdd cds csg csd css cgb cdb csb cbb
        capbd capbs qg qb qd qs qinv qdef gcrg gtau vgsteff vdseff weff leff
        corl_d corl_g corl_tau corl_mode
    """.split()
    native = {
        "ng_id": "BSIM4_CD", "ng_vgs": "BSIM4_VGS", "ng_vds": "BSIM4_VDS",
        "ng_vbs": "BSIM4_VBS", "ng_cgg": "BSIM4_CGGB",
        "ng_cgso": "BSIM4_CGSO", "ng_cgdo": "BSIM4_CGDO",
    }
    names = re.findall(r'"(\w+)".*PARA_KIND_OPVAR\|PARA_TY_REAL', header)
    selectors = re.search(r'oid\[\] = \{([^}]+)\}', header)[1].split(",")
    if names != existing + list(native) or selectors[len(existing):] != list(native.values()):
        raise ValueError("unexpected BSIM4 opvar layout or native ask selectors")


def fixtures(root, dest):
    with tempfile.TemporaryDirectory(dir=dest) as directory:
        tmp = Path(directory)
        builder.build(root, dest / "bsim4_ecl.osdi", tmp)
        check_opvars((tmp / "params.h").read_text())
        source = builder.HERE / "bsim4_ecl_parity.c"
        if os.name == "nt":
            command = [os.getenv("CC", "cl.exe"), "/nologo", "/std:c11", "/O2",
                       "/fp:precise", "/I", tmp, source, "/Fe:" + str(dest / "parity.exe")]
        else:
            # Exercise the native interpolation and the scalar oracle in one TU.
            arch = ["-mavx2"] if builder.host_march() == "x86-64-v3" else []
            command = [os.getenv("CC", "cc"), "-std=c11", "-pthread", "-O3", "-ffp-contract=off",
                       "-fno-math-errno", *arch, "-I", tmp, source, "-lm", "-o", dest / "parity"]
        subprocess.run(command, cwd=tmp, check=True)


if __name__ == "__main__":
    fixtures(*map(Path, sys.argv[1:]))
