# SPDX-License-Identifier: Apache-2.0 OR MIT
"""Build the adapter and its independent AC oracle for the Rust unit tests."""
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
        with mock.patch.object(builder.platform, "machine", return_value="x86_64"), \
                mock.patch.object(builder, "host_march", return_value="x86-64-v3"):
            args = builder.parse_args(["bundle", "model.osdi"])
            flags = builder.compiler_flags(args.march)
            self.assertIn("-march=x86-64-v3", flags)
            self.assertIn("-ffp-contract=off", flags)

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
