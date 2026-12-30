# SPDX-License-Identifier: Apache-2.0 OR MIT
"""CLI instruction checks. Assemble test binaries without executing them."""
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

if __package__:
    from . import check_osdi_isa as checker
else:
    import check_osdi_isa as checker


ELF = "zams:     file format elf64-x86-64"
COMPRESS = "_RNvNtNtCsaU3jlx11vsc_4zams7compile6sha25612compress_sha"
CLI_COMPRESS = "_RNvNtNtCsaU3jlx11vsc_8zams_cli7compile6sha25612compress_sha"
SHA = "  0: 0f 38 cb ca    sha256rnds2 %xmm0,%xmm2,%xmm1"
VEX = "  0: c5 f8 77       vzeroupper"


class BinaryTests(unittest.TestCase):
    def test_only_dispatched_instructions_in_exact_rust_symbol(self):
        check = checker.check_binary_disassembly
        for symbol in (COMPRESS, CLI_COMPRESS):
            with self.subTest(symbol=symbol):
                check([ELF, f"0 <{symbol}>:", SHA])
                with self.assertRaisesRegex(ValueError, "vzeroupper"):
                    check([ELF, f"0 <{symbol}>:", VEX])
        for symbol in (COMPRESS + ".cold", COMPRESS + "@plt", COMPRESS.replace("4zams", "4spam"),
                       COMPRESS.replace("12compress_sha", "8compress"), CLI_COMPRESS + ".cold"):
            with self.subTest(symbol=symbol), self.assertRaisesRegex(ValueError, "sha256rnds2"):
                check([ELF, f"0 <{symbol}>:", SHA])

    def test_unparsed_label_and_section_end_symbol_scope(self):
        for boundary in ("0x10 <other>:", "Disassembly of section .init:"):
            with self.subTest(boundary=boundary), self.assertRaisesRegex(ValueError, "sha256rnds2"):
                checker.check_binary_disassembly([ELF, f"0 <{COMPRESS}>:", SHA, boundary, SHA])
            with self.subTest(boundary=boundary), self.assertRaisesRegex(ValueError, "vzeroupper"):
                checker.check_binary_disassembly([ELF, "0 <fast>:", VEX, boundary, VEX], {"fast"})
            with self.subTest(boundary=boundary), self.assertRaisesRegex(ValueError, "outside"):
                checker.check_disassembly(["0 <ax_channel_avx2>:", VEX, boundary, VEX], "x86-64", True)

    def test_objdump_failure_after_valid_instructions(self):
        with mock.patch.object(subprocess, "Popen") as popen:
            dump = popen.return_value.__enter__.return_value
            dump.stdout = [ELF, "  0: c3 ret"]
            dump.wait.return_value = 1
            with self.assertRaisesRegex(ValueError, "objdump failed"):
                checker.check_binary(Path("zams"), set())

    def test_tzcnt_encoding_is_also_rep_bsf(self):
        line = "  0: f3 0f bc c1 tzcnt %ecx,%eax"
        self.assertEqual(checker.check_binary_disassembly([ELF, line]), 1)
        checker.check_disassembly([line], "x86-64", False)

    def test_lzcnt_and_rex2_in_binary_and_model(self):
        # Older objdump versions cannot decode REX2. Include decoded forms
        # to exercise the prefix check even when the mnemonic is ordinary.
        for op in ("f3 0f bd c1 lzcnt %ecx,%eax", "d5 40 01 c1 add %r16d,%ecx",
                   "66 d5 40 01 c1 add %r16w,%cx"):
            with self.subTest(op=op), self.assertRaisesRegex(ValueError, "outside x86-64-v2"):
                checker.check_binary_disassembly([ELF, "  0: " + op])
            with self.subTest(op=op), self.assertRaisesRegex(ValueError, "outside x86-64|REX2"):
                checker.check_disassembly(["  0: " + op], "x86-64", False)

    def test_prefixes_registers_and_undecoded_bytes(self):
        for op in ("65 67 c4 00 00 00    vector", "2e 62 00 00 00    vector",
                   "90    vector %zmm17", "ff    (bad)", "ff    .byte 0xff", "vzeroupper"):
            with self.subTest(op=op), self.assertRaisesRegex(ValueError, "main"):
                checker.check_binary_disassembly([ELF, "0 <main>:", "  0: " + op])
        with self.assertRaisesRegex(ValueError, "no disassembly"):
            checker.check_binary_disassembly([ELF])
        with self.assertRaisesRegex(ValueError, "x86-64 ELF"):
            checker.check_binary_disassembly(["other: file format elf32-i386", "  0: c3 ret"])

    def test_runtime_scalar_fma_does_not_allow_packed_or_evex(self):
        symbol = ("_RNvNtNtNtNtNtCsaoqDdJB9WAk_17compiler_builtins4math9libm_math"
                  "4arch3x863fma12fma_with_fma")
        lines = [ELF, f"0 <{symbol}>:"]
        checker.check_binary_disassembly(lines + ["  0: c4 e2 f1 a9 c2 vfmadd213sd %xmm2,%xmm1,%xmm0"])
        for op in ("c4 e2 f5 a8 c2 vfmadd213pd %ymm2,%ymm1,%ymm0",
                   "62 f2 f5 08 a9 c2 vfmadd213sd %xmm2,%xmm1,%xmm0"):
            with self.subTest(op=op), self.assertRaisesRegex(ValueError, "outside x86-64-v2"):
                checker.check_binary_disassembly(lines + ["  0: " + op])


@unittest.skipUnless(sys.platform == "linux" and platform.machine() == "x86_64", "x86-64 ELF")
class LinkedBinaryTests(unittest.TestCase):
    def verify(self, code, *options, error=None, baseline="x86-64-v2", model=False):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "probe"
            source = ".text\n.global _start\n_start:\n" + code + "\nret\n"
            subprocess.run(["cc", "-nostdlib", "-x", "assembler", "-", "-o", path],
                           input=source, text=True, check=True)
            mode = ["--bsim4" if model else "--binary", path]
            result = subprocess.run([sys.executable, checker.__file__, *mode,
                                     "--baseline", baseline, *options],
                                    text=True, capture_output=True)
            if error is None:
                self.assertEqual(result.returncode, 0, result.stderr)
                if not model:
                    self.assertIn("PASS", result.stdout)
            else:
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(error, result.stderr)

    def test_baseline_and_immediate_bytes(self):
        self.verify("mov $0xd562c5c4,%eax\npopcnt %eax,%eax\nrep bsf %ecx,%eax")

    def test_strict_model_baselines(self):
        common = "mov $0xd562c5c4,%eax\npopcnt %eax,%eax\ncrc32 %ecx,%eax"
        self.verify(common, model=True)
        extensions = ["vpaddd %ymm0,%ymm1,%ymm2", "vzeroupper", "vcvtph2ps %xmm1,%ymm0",
                      "andn %eax,%ecx,%edx", "pdep %eax,%ecx,%edx", "movbe (%rcx),%eax",
                      "lzcnt %ecx,%eax", "tzcnt %ecx,%eax", "xsave (%rax)"]
        for model in (False, True):
            self.verify("\n".join([common, *extensions]), baseline="x86-64-v3", model=model)
        for op in extensions:
            with self.subTest(op=op):
                self.verify("nop\nax_channel_avx2: " + op, model=True, error="outside x86-64-v2 in ax_channel_avx2")

    def test_v3_forbids_fma_evex_masks_and_other_extensions(self):
        for op in ("vfmadd132pd %ymm0,%ymm1,%ymm2", "vfnmsub231sd %xmm0,%xmm1,%xmm2",
                   "vfmaddsub213pd %ymm0,%ymm1,%ymm2", "vaddpd %zmm0,%zmm1,%zmm2",
                   "{evex} vaddpd %xmm0,%xmm1,%xmm2", "kmovw %k0,%k1",
                   "vaesenc %xmm0,%xmm1,%xmm2", "sha256rnds2 %xmm0,%xmm1,%xmm2",
                   "adcx %ecx,%eax", "rdrand %eax", "clwb (%rax)", "xsaveopt (%rax)"):
            for model in (False, True):
                with self.subTest(op=op, model=model):
                    self.verify("nop\nax_channel_avx512: " + op, baseline="x86-64-v3",
                                model=model, error="outside x86-64-v3 in ax_channel_avx512")
        self.verify("vzeroupper", "--allow-symbol", "_start", baseline="x86-64-v3",
                    error="--allow-symbol requires")

    def test_reject_legacy_extensions(self):
        for op in ("lzcnt %ecx,%eax", "movbe (%rcx),%eax", "adcx %ecx,%eax", "adox %ecx,%eax",
                   "aesenc %xmm0,%xmm2", "aeskeygenassist $1,%xmm0,%xmm2",
                   "pclmulqdq $0,%xmm1,%xmm0", "gf2p8mulb %xmm0,%xmm1", "gf2p8affineqb $1,%xmm1,%xmm0",
                   "rdrand %eax", "rdseed %eax", "xsavec (%rax)", "xsaveopt (%rax)", "xsaves (%rax)",
                   "xsavec64 (%rax)", "xsaveopt64 (%rax)", "xsaves64 (%rax)"):
            with self.subTest(op=op):
                self.verify(op, error="outside x86-64-v2 in _start")

    def test_reject_vector_and_legacy_sha(self):
        for op in ("vzeroupper", "vpaddd %ymm0,%ymm1,%ymm2", "vaddpd %zmm0,%zmm1,%zmm2",
                   "sha256rnds2 %xmm0,%xmm1,%xmm2", "sha1msg1 %xmm1,%xmm2"):
            with self.subTest(op=op):
                self.verify(op, error="outside x86-64-v2 in _start")

    def test_repeatable_exact_allowlist(self):
        code = "ret\nfast: vzeroupper\nother: sha1msg1 %xmm1,%xmm2"
        self.verify(code, "--allow-symbol", "fast", "--allow-symbol", "other")
        self.verify(code, "--allow-symbol", "fast", error="in other")
        self.verify(code, "--allow-symbol", "fas", error="in fast")

    def test_no_binary_exceptions_in_model_mode(self):
        result = subprocess.run([sys.executable, checker.__file__, "--march", "x86-64",
                                 "--allow-symbol", "eval", "model.osdi"], text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("require --binary", result.stderr)


if __name__ == "__main__":
    unittest.main()
