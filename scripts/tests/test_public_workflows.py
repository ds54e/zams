"""Check the published release and CI workflows without a development checkout."""
import contextlib
import importlib.util
import io
import os
from pathlib import Path
import re
import tempfile
import unittest


SCRIPTS = Path(__file__).resolve().parents[1]
WORKFLOWS = SCRIPTS.parent / ".github/workflows"
spec = importlib.util.spec_from_file_location("ci_mirror", SCRIPTS / "ci_mirror.py")
ci_mirror = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ci_mirror)


def workflow_jobs(text):
    """Split a workflow into its jobs, keyed by job ID."""
    parts = re.split(r"^  ([\w-]+):\n", text.split("\njobs:\n")[1], flags=re.MULTILINE)
    return dict(zip(parts[1::2], parts[2::2]))


def check_names(jobs):
    """Expand one-dimensional matrices into GitHub check names."""
    names = []
    for job, body in jobs.items():
        matrix = re.search(r"^      matrix:\n((?: {8}.*\n)+)", body, re.MULTILINE)
        if not matrix:
            names.append(job)
            continue
        axis = re.fullmatch(r" {8}\w+: \[(.+)\]\n", matrix[1])
        assert axis, f"unsupported matrix in {job}"
        names += [f"{job} ({value.strip()})" for value in axis[1].split(",")]
    return names


def cargo_test_commands(script):
    """Join Bash and PowerShell continuations before matching test commands."""
    script = re.sub(r"[\\`]\n\s*", " ", script)
    return re.findall(r"^ *(?:run: )?(cargo test .*)", script, re.MULTILINE)


def leg_commands(job, leg):
    steps = [step for step in re.split(r"^      - ", job, flags=re.MULTILINE)
             if f"if: matrix.leg == '{leg}'\n" in step]
    return cargo_test_commands("\n".join(steps))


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
        jobs = workflow_jobs(ci_text)
        self.assertIn("leg: [cli-0, cli-1, cli-2, remaining-workspace, static-release-smoke]", jobs["test-windows"])
        self.assertIn("leg: [solve, cli-0, cli-1]", jobs["test"])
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

    def test_release_preflight_requires_every_public_ci_job(self):
        jobs = workflow_jobs((WORKFLOWS / "public-ci.yml").read_text())
        needs = re.search(r"needs: \[(.+)\]", jobs["ci-gate"])[1].split(", ")
        self.assertCountEqual(needs, set(jobs) - {"ci-gate"})
        release = workflow_jobs((WORKFLOWS / "release.yml").read_text())
        listed = re.search(r"\$jobs \|\s*\[(.*?)\]\s*\| all\(", release["preflight"], re.DOTALL)
        # ci-gate already rejects a failed docs or lint job.
        expected = [name for name in check_names(jobs) if name not in ("docs", "lint")]
        self.assertGreater(len(expected), 10)
        self.assertCountEqual(re.findall(r'"([^"]+)"', listed[1]), expected)

    def test_cli_legs_cover_every_target_once(self):
        crate = SCRIPTS.parent / "crates/zams-cli"
        targets = {path.stem for path in (crate / "tests").glob("*.rs")}
        targets |= {path.parent.name for path in (crate / "tests").glob("*/main.rs")}
        self.assertGreater(len(targets), 20)
        jobs = workflow_jobs((WORKFLOWS / "public-ci.yml").read_text())
        for job, legs, rest in (
            ("test", ("cli-0", "cli-1"), "solve"),
            ("test-windows", ("cli-0", "cli-1", "cli-2"), "remaining-workspace"),
        ):
            with self.subTest(job=job):
                selected = []
                for leg in legs:
                    commands = leg_commands(jobs[job], leg)
                    self.assertEqual(len(commands), 2 if leg == "cli-0" else 1, leg)
                    for command in commands:
                        self.assertIn("--offline --locked -p zams-cli ", command)
                    if leg == "cli-0":
                        # Any explicit target disables Cargo's default selection.
                        self.assertRegex(commands[0], r" --lib\b")
                        self.assertRegex(commands[0], r" --bins\b")
                        self.assertRegex(commands[1], r" --doc\b")
                    args = " ".join(cmd.split(" -- ")[0] for cmd in commands)
                    leg_targets = re.findall(r"--test ([\w-]+)", args)
                    self.assertTrue(leg_targets, leg)
                    selected.extend(leg_targets)
                self.assertCountEqual(selected, targets)
                others = leg_commands(jobs[job], rest)
                self.assertEqual(len(others), 1)
                self.assertIn("--workspace --exclude zams-cli", others[0])
                self.assertNotIn("--exclude zams-solve", others[0])
                self.assertNotRegex(others[0].split(" -- ")[0], r" --(lib|bins|doc|tests?)\b")

    def test_macos_runs_hb_and_native_bsim4(self):
        jobs = workflow_jobs((WORKFLOWS / "public-ci.yml").read_text())
        commands = cargo_test_commands(jobs["test-macos"])
        required = {
            "zams-solve": ("v0460_hb_turbo", "v0460_native_bsim4_soa", "v0470_pss_turbo"),
            "zams-cli": ("v0440_sim_windows", "v0460_cli_native_bsim4"),
        }
        for crate, targets in required.items():
            with self.subTest(crate=crate):
                prefix = f"cargo test --offline --locked -p {crate} "
                args = " ".join(cmd.split(" -- ")[0] for cmd in commands if cmd.startswith(prefix))
                selected = re.findall(r"--test (\w+)", args)
                for target in targets:
                    self.assertEqual(selected.count(target), 1, target)

    def test_archive_smoke_expects_the_current_result_schema(self):
        smoke = (SCRIPTS / "archive_smoke.py").read_text()
        cli = (SCRIPTS.parent / "crates/zams-cli/src/sim/summary.rs").read_text()
        schema = re.search(r"zams\.result/\d+", cli)[0]
        self.assertEqual(re.findall(r"zams\.result/\d+", smoke), [schema])


class CiMirror(unittest.TestCase):
    def test_strict_lint_rejects_new_and_stale_calls(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            tests = Path(tmp)
            (tests / "a.rs").write_text('Command::new(\n    "opensta",\n)')
            self.assertEqual(ci_mirror.lint_oracles(True, tests, {"a.rs": 1}), 0)
            self.assertEqual(ci_mirror.lint_oracles(True, tests, {}), 1)
            self.assertEqual(ci_mirror.lint_oracles(False, tests, {}), 0)
            self.assertEqual(ci_mirror.lint_oracles(True, tests, {"a.rs": 2}), 1)
            self.assertEqual(ci_mirror.lint_oracles(True), 0)

    def test_sterile_environment(self):
        with tempfile.TemporaryDirectory() as tmp:
            tools, scratch, home = (Path(tmp) / name for name in ("bin", "scratch", "home"))
            for directory in (tools, scratch):
                directory.mkdir()
            for name in ("sta", "opensta", "ngspice", "xezim", "verilator", "python3"):
                (tools / name).write_text("")
            base = {"PATH": str(tools), "XDG_CACHE_HOME": "x", "XDG_RUNTIME_DIR": "keep",
                    "XEZIM_BIN": "x", "ZAMS_OSDI_DIR": "x", "ZAMS_REQUIRE_STA": "1",
                    "RUSTUP_HOME": "explicit"}
            env = ci_mirror.sterile_env(base, "ubuntu", str(scratch), home)
            self.assertEqual(set(os.listdir(env["PATH"])), {"verilator", "python3"})
            self.assertEqual(env["CARGO_HOME"], str(home / ".cargo"))
            self.assertEqual(env["RUSTUP_HOME"], "explicit")
            self.assertTrue(Path(env["HOME"]).is_relative_to(scratch))
            self.assertEqual(env["XDG_RUNTIME_DIR"], "keep")
            self.assertFalse([key for key in env if key.startswith(("ZAMS_", "XEZIM_"))])
            self.assertNotIn("XDG_CACHE_HOME", env)

    def test_windows_path_rules(self):
        with tempfile.TemporaryDirectory() as tmp:
            tools, clean, scratch = (Path(tmp) / name for name in ("bin", "clean", "scratch"))
            for directory in (tools, clean, scratch):
                directory.mkdir()
            for name in ("STA.EXE", "opensta.cmd", "sta.dll", "python.exe"):
                (tools / name).write_text("")
            path = ci_mirror.sterile_path(f"{tools};;{clean}", {"sta", "opensta"}, str(scratch),
                                          pathsep=";", windows=True)
            overlay, kept = path.split(";")
            self.assertEqual(kept, str(clean))
            self.assertEqual(set(os.listdir(overlay)), {"sta.dll", "python.exe"})


if __name__ == "__main__":
    unittest.main()
