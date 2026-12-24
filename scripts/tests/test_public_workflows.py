"""Check the published release and CI workflows without a development checkout."""
from pathlib import Path
import re
import unittest


SCRIPTS = Path(__file__).resolve().parents[1]


class PublicWorkflows(unittest.TestCase):
    def test_native_macos_release_and_archive(self):
        workflows = SCRIPTS.parent / ".github/workflows"
        release = (workflows / "release.yml").read_text()
        self.assertIn("runner: macos-15", release)
        self.assertIn("host: aarch64-apple-darwin", release)
        native = release.split("Build native macOS and Windows release binaries")[1].split("      - name:")[0]
        self.assertIn("matrix.platform.os != 'linux' && matrix.package == 'cli'", native)
        self.assertIn("./target/release/zams-bench --verify", native)
        self.assertNotIn("--test v020_cross_os_paths", native)
        self.assertIn("scripts/archive_smoke.py --zams", release)
        self.assertIn("--test v020_cross_os_paths", (workflows / "public-ci.yml").read_text())
        self.assertIn("zams-$GITHUB_REF_NAME-macos-aarch64.tar.gz", release)
        archive = (workflows / "osdi-archive.yml").read_text().split("  archive-macos:")[1]
        self.assertLess(archive.index("actions/download-artifact"), archive.index("osdi_release.py verify"))
        self.assertLess(archive.index("osdi_release.py verify"), archive.index("prepare_bsim4_ecl.py"))
        self.assertLess(archive.index("prepare_bsim4_ecl.py"), archive.index("lipo -archs"))
        self.assertLess(archive.index("otool -hv"), archive.index("*package"))
        build = (workflows / "osdi-archive.yml").read_text()
        self.assertLess(archive.index("*verify-archive"), archive.index("actions/upload-artifact"))
        self.assertIn("archive-windows:", build)
        self.assertIn("--second-builder", build)
        self.assertNotIn("secrets.", build)
        self.assertNotIn("release_signed", build)
        self.assertNotIn("sign_osdi_manifest.sh", build)
        self.assertIn("sign_osdi_manifest.sh", release)

    def test_manylinux_images_are_pinned(self):
        workflows = SCRIPTS.parent / ".github/workflows"
        pins = {}
        for name in ("release.yml", "osdi-archive.yml"):
            with self.subTest(workflow=name):
                workflow = (workflows / name).read_text()
                self.assertEqual(workflow.count("manylinux_2_28_"), 2)
                for arch in ("x86_64", "aarch64"):
                    match = re.search(
                        rf"arch: {arch}\n +manylinux_image: quay\.io/pypa/manylinux_2_28_{arch}"
                        r"@sha256:([0-9a-f]{64})$",
                        workflow, re.MULTILINE,
                    )
                    self.assertIsNotNone(match, f"Missing pinned {arch} image")
                    digest = match.group(1)
                    self.assertEqual(pins.setdefault(arch, digest), digest)
                self.assertNotEqual(pins["x86_64"], pins["aarch64"])

    def test_public_ci_workflow_has_docs_fastpath_and_gate(self):
        ci_text = (SCRIPTS.parent / ".github/workflows/public-ci.yml").read_text()
        self.assertIn("CARGO_INCREMENTAL: \"0\"", ci_text)
        self.assertIn("branches: [main, 'release/**']", ci_text)
        self.assertIn("needs: [docs]", ci_text)
        self.assertIn("needs.docs.outputs.run_code != 'false'", ci_text)
        self.assertIn("test-windows:", ci_text)
        self.assertIn("leg: [cli-0, cli-1, remaining-workspace, static-release-smoke]", ci_text)
        self.assertIn("leg: [solve, cli-0, cli-1]", ci_text)
        self.assertIn("cargo test --offline --locked -p zams-cli", ci_text)
        self.assertIn("cargo test --offline --locked --workspace --exclude zams-cli", ci_text)
        self.assertIn("-fuse-ld=lld", ci_text)
        self.assertIn("+crt-static", ci_text)
        self.assertIn("ExtractToFile", ci_text)
        self.assertLess(
            ci_text.index(r"C:\hostedtoolcache\windows\Python\3.*\x64"),
            ci_text.index("Install MSYS2 Icarus Verilog"),
        )
        gate = ci_text.partition("\n  ci-gate:\n")[2]
        self.assertIn("needs: [docs, lint, test, test-windows, test-macos, cosim-runners, release]", gate)
        self.assertIn("MAC_RES: ${{ needs.test-macos.result }}", gate)
        checks = gate.partition('if [[ "$RUN_CODE" == "false" ]]; then')[2]
        fast_path, _, code_path = checks.partition("else")
        self.assertIn('test "$MAC_RES" = "skipped"', fast_path)
        self.assertIn('test "$MAC_RES" = "success"', code_path)
        self.assertIn("scripts/tests/test_build_osdi_archive.py", ci_text)
        self.assertIn("scripts/tests/test_check_glibc_max.py", ci_text)
        self.assertIn("scripts/tests/test_sign_osdi_manifest.py", ci_text)
        self.assertIn("ci-gate:", ci_text)
        self.assertIn("docs_scope.py", ci_text)
        self.assertIn("docs_only_paths.txt", ci_text)
        self.assertIn("cancel-in-progress: ${{ github.event_name != 'push' }}", ci_text)
        self.assertIn("Add-MpPreference -ExclusionPath", ci_text)


if __name__ == "__main__":
    unittest.main()
