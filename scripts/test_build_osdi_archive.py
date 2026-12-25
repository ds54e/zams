# SPDX-License-Identifier: Apache-2.0
"""Instruction-set checks for the Linux OSDI archive and local toolchain."""

from pathlib import Path
import platform
import runpy
import subprocess
import sys
import tempfile
import unittest


CHECKER = Path(__file__).resolve().parents[1] / "crates/zams-osdi/pdk/check_osdi_isa.py"
check_disassembly = runpy.run_path(str(CHECKER))["check_disassembly"]
VEX = "c5 fd 58 c1       vaddpd %ymm1,%ymm0,%ymm0"
EVEX = "62 f1 fd 48 58 c1 vaddpd %zmm1,%zmm0,%zmm0"


class BaselineTests(unittest.TestCase):
    def test_instruction_boundaries_and_prefixes(self):
        check_disassembly(["0 <eval>:", " 0: b8 c4 c5 62 00    mov $0x62c5c4,%eax"],
                          "x86-64", False)
        for prefix in ("c4", "c5", "62", "67 62", "65 67 c4", "2e c5"):
            with self.subTest(prefix=prefix), self.assertRaisesRegex(ValueError, "VEX/EVEX"):
                check_disassembly(["0 <eval>:", f" 0: {prefix} 00 00 00    vector"], "x86-64", True)

    def test_only_exact_private_symbols_in_bsim4(self):
        for name in ("eval", "eval_avx2", "ax_channel_avx2.cold", "ax_bias_avx512@plt"):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "outside"):
                check_disassembly(["0 <ax_channel_avx2>:", f" 0: {VEX}",
                                   f"4 <{name}>:", f" 4: {VEX}"], "x86-64", True)
        with self.assertRaisesRegex(ValueError, "outside"):
            check_disassembly(["0 <ax_channel_avx2>:", f" 0: {VEX}"], "x86-64", False)
        with self.assertRaisesRegex(ValueError, "outside"):
            check_disassembly(["0 <ax_channel_avx512>:", "Disassembly of section .init:",
                               f" 0: {EVEX}"], "x86-64", True)

    def test_rejects_evex_in_avx2_and_all_fma_families(self):
        with self.assertRaisesRegex(ValueError, "EVEX in ax_current_avx2"):
            check_disassembly(["0 <ax_current_avx2>:", f" 0: {EVEX}"], "x86-64", True)
        for name in ("vfmadd132pd", "vfmsub213sd", "vfnmadd231pd", "vfnmsub132sd", "vfmaddsub213pd"):
            for tier in ("avx2", "avx512"):
                with self.subTest(name=name, tier=tier), self.assertRaisesRegex(ValueError, "FMA"):
                    check_disassembly([f"0 <ax_bias_{tier}>:", f" 0: c4 e2 fd 98 c1    {name}"],
                                      "x86-64", True)

    def test_rejects_missing_disassembly_and_scalar_only_archive(self):
        with self.assertRaisesRegex(ValueError, "no disassembly"):
            check_disassembly(["0 <eval>:"], "x86-64", False)
        with self.assertRaisesRegex(ValueError, "missing dispatched avx2"):
            check_disassembly(["0 <eval>:", " 0: c3    ret"], "x86-64", True)

    def test_arm_baseline_preserves_sve_check(self):
        check_disassembly([" 0: 14000000   b 0 <z1>"], "armv8-a", False)
        for op in ("ptrue p0.b", "add z31.d, z0.d, z1.d"):
            with self.assertRaisesRegex(ValueError, "SVE"):
                check_disassembly([f" 0: 00000000   {op}"], "armv8-a", False)


@unittest.skipUnless(sys.platform == "linux" and platform.machine() == "x86_64", "GNU x86-64 binutils")
class LinkedModelTests(unittest.TestCase):
    def verify(self, wide, *, narrow="vaddpd %ymm0,%ymm1,%ymm2", error=None):
        # Assemble but never execute the test object, even on an AVX-512 host.
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bsim4_ecl.osdi"
            source = f"""
                .text
                eval: ret
                ax_channel_avx2: {narrow}
                ax_channel_avx512: {wide}
                zams_det_log_avx512: ret
            """
            subprocess.run(["cc", "-shared", "-nostdlib", "-x", "assembler", "-", "-o", path],
                           input=source, text=True, check=True)
            result = subprocess.run([sys.executable, CHECKER, "--march", "x86-64", "--bsim4", path],
                                    text=True, capture_output=True)
            if error is None:
                self.assertEqual(result.returncode, 0, result.stderr)
            else:
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(error, result.stderr)

    def test_real_vex_evex_and_narrow_inserts(self):
        self.verify("vinsertf32x4 $1,%xmm0,%ymm1,%ymm2\nvaddpd %zmm0,%zmm1,%zmm2")
        self.verify("ret", error="missing dispatched avx512")

    def test_unchecked_extensions_and_fused_arithmetic(self):
        self.verify("vextractf64x2 $1,%ymm1,%xmm0", error="exceeds")  # AVX-512DQ+VL
        self.verify("vpaddb %zmm1,%zmm2,%zmm3", error="exceeds")  # AVX-512BW
        self.verify("vfmadd132pd %zmm1,%zmm2,%zmm3", error="FMA")
        self.verify("vaddpd %zmm0,%zmm1,%zmm2", narrow="kmovw %k0,%k1", error="exceeds")


if __name__ == "__main__":
    unittest.main()
