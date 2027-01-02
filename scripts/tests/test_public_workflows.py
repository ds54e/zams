"""Check the published release and CI workflows without a development checkout."""
import contextlib
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
import textwrap
import unittest
from unittest import mock
import zipfile

SCRIPTS = Path(__file__).resolve().parents[1]
WORKFLOWS = SCRIPTS.parent / ".github/workflows"
TEST = "cargo test --offline --locked --no-fail-fast"
CLI_LEGS = ("cli-0", "cli-1", "cli-2", "cli-3", "cli-4", "cli-5", "cli-6")
LINUX_LEGS = ("solve-a", "solve-b", "solve-c", "solve-d", *CLI_LEGS)
FAST_WINDOWS_LEGS = ("curated", "curated-integration", "static-release-smoke")
FULL_WINDOWS_LEGS = (*CLI_LEGS, "solve-lib-a", "solve-lib-b", "solve-int-a", "solve-int-b", "solve-int-c", "workspace")
SHARD_RUN = "python scripts/windows_full_shards.py run"


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


ci_mirror = load_script("ci_mirror")
windows_full_shards = load_script("windows_full_shards")
release_ci = load_script("verify_release_ci")


def workflow_jobs(text):
    """Split a workflow into its jobs, keyed by job ID."""
    parts = re.split(r"^  ([\w-]+):\n", text.split("\njobs:\n")[1], flags=re.MULTILINE)
    return dict(zip(parts[1::2], parts[2::2]))


def windows_legs(docs):
    """Read the actual release-push and default outputs in order."""
    conditional = docs.split('if [[ "$RELEASE_PUSH" == "true" ]]; then\n')[1].split('          fi\n')[0]
    return [json.loads(re.fullmatch(r'''echo 'windows_legs=(.+)' >> "\$GITHUB_OUTPUT"''', branch.strip())[1])
            for branch in conditional.split("          else\n")]


def check_names(jobs, windows=FAST_WINDOWS_LEGS):
    """Expand one-dimensional matrices into GitHub check names."""
    names = []
    for job, body in jobs.items():
        matrix = re.search(r"^      matrix:\n((?: {8}.*\n)+)", body, re.MULTILINE)
        if not matrix:
            names.append(job)
            continue
        if matrix[1].strip() == "leg: ${{ fromJson(needs.docs.outputs.windows_legs) }}":
            assert job == "test-windows"
            names += [f"{job} ({leg})" for leg in windows]
            continue
        axis = re.fullmatch(r" {8}\w+: \[(.+)\]\n", matrix[1])
        assert axis, f"unsupported matrix in {job}"
        names += [f"{job} ({value.strip()})" for value in axis[1].split(",")]
    return names


def cargo_test_commands(script):
    """Join continuations and strip environment assignments and shell status handling."""
    script = re.sub(r"[\\`]\n\s*", " ", script)
    return [" ".join(cmd.split()) for cmd in re.findall(r"\bcargo +test\b[^\n|;&]*", script)]


def matrix_commands(script):
    """Count the shard runner like the single cargo test invocation it wraps."""
    runners = re.findall(r"^ +(" + re.escape(SHARD_RUN) + r" .+)$", script, re.MULTILINE)
    return runners + [cmd for cmd in cargo_test_commands(script) if " -- --list " not in cmd]


def leg_commands(job, leg):
    steps = [step for step in re.split(r"^      - ", job, flags=re.MULTILINE)
             if f"if: matrix.leg == '{leg}'\n" in step]
    return matrix_commands("\n".join(steps))


def auto_targets(crate, directory="tests"):
    """Cargo discovers name.rs and name/main.rs, excluding opt-in overlays."""
    root = SCRIPTS.parent / "crates" / crate / directory
    return {p.stem for p in root.glob("*.rs")} | {p.parent.name for p in root.glob("*/main.rs")}


def cli_unit_executables():
    # --lib --bins builds harnesses for src/lib.rs, src/main.rs and src/bin/*.
    return 2 + len(auto_targets("zams-cli", "src/bin"))


def windows_setup(workflow):
    """Compare workflow and job env, toolchain, cache and fetch before tests diverge."""
    header = workflow.split("\njobs:\n")[0]
    job = workflow_jobs(workflow)["test-windows"].split("      - name: Build static-CRT")[0]
    env = [m[0] for m in re.finditer(r"^( *)env:.*\n(?:\1  .*\n)*", header + "\n" + job, re.MULTILINE)]
    setup = job.split("    steps:\n")[1].split("      - name: Test ")[0]
    return env, setup.replace("        if: matrix.leg != 'static-release-smoke'\n", "")


class PublicWorkflows(unittest.TestCase):
    def test_native_macos_release_and_archive(self):
        workflows = SCRIPTS.parent / ".github/workflows"
        release = (workflows / "release.yml").read_text()
        self.assertIn("runner: macos-15", release)
        self.assertIn("host: aarch64-apple-darwin", release)
        native = release.split("Build native macOS and Windows release binaries")[1].split("      - name:")[0]
        self.assertIn("matrix.platform.os != 'linux' && matrix.package == 'cli'", native)
        self.assertIn('RELEASE_REQUIRE_GIT_SHA: "1"', native)
        self.assertIn("./target/release/zams-bench --verify", native)
        self.assertNotIn("--test v020_cross_os_paths", native)
        self.assertIn("scripts/archive_smoke.py --zams", release)
        self.assertIn("--test v020_cross_os_paths", (workflows / "public-ci.yml").read_text())
        self.assertIn("zams-$RELEASE_TAG-macos-aarch64.tar.gz", release)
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

    @unittest.skipUnless(shutil.which("bash") and shutil.which("git"), "requires Bash and Git")
    def test_replay_check_requires_a_prior_commit_after_rewrite(self):
        docs = workflow_jobs((WORKFLOWS / "public-ci.yml").read_text())["docs"]
        script = textwrap.dedent(docs.split("run: |\n", 1)[1].split("      - name:", 1)[0])
        with tempfile.TemporaryDirectory() as tmp:
            def git(*args):
                return subprocess.check_output(
                    ["git", "-c", "user.name=Test", "-c", "user.email=test@example.org", *args],
                    cwd=tmp, text=True, stderr=subprocess.PIPE).strip()

            git("init")
            git("commit", "--allow-empty", "-qm", "Old history")
            before = git("rev-parse", "HEAD")
            git("checkout", "--orphan", "rewritten")
            git("commit", "--allow-empty", "-qm", "New root")
            git("commit", "--allow-empty", "-qm", "New tip")
            git("update-ref", "refs/remotes/origin/main", "HEAD")
            check = Path(tmp) / "scripts/check_invariants.sh"
            check.parent.mkdir()
            check.write_text('#!/bin/sh\necho "$@"\n')
            check.chmod(0o755)

            def replay():
                return subprocess.run(["bash", "-c", script], cwd=tmp, text=True, capture_output=True,
                                      env=dict(os.environ, PR_BASE="", PUSH_BEFORE=before))

            failure = replay()
            self.assertNotEqual(failure.returncode, 0)
            self.assertIn("No usable merge base", failure.stderr)
            self.assertEqual(failure.stdout, "")
            git("tag", "prior", "HEAD^")
            result = replay()
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout.strip(), "--replay-only " + git("rev-parse", "HEAD^"))

    def test_public_ci_workflow_has_docs_fastpath_and_gate(self):
        ci_text = (SCRIPTS.parent / ".github/workflows/public-ci.yml").read_text()
        self.assertIn("CARGO_INCREMENTAL: \"0\"", ci_text)
        triggers = ci_text.split("on:\n", 1)[1].split("\n\n", 1)[0]
        self.assertIn("  push:\n    branches: [main, 'release/**']\n", triggers)
        self.assertNotIn("rc/**", triggers)
        self.assertIn("needs: [docs]", ci_text)
        self.assertIn("needs.docs.outputs.run_code != 'false'", ci_text)
        jobs = workflow_jobs(ci_text)
        replay = jobs["docs"].split('./scripts/check_invariants.sh --replay-only "$base"', 1)
        self.assertEqual(len(replay), 2)
        self.assertIn('|| ! git merge-base --is-ancestor "$base" HEAD 2>/dev/null; then', replay[0])
        self.assertEqual(len(check_names(jobs)), 25)
        for job, legs in (("test", LINUX_LEGS), ("test-windows", FAST_WINDOWS_LEGS)):
            self.assertEqual(check_names({job: jobs[job]}), [f"{job} ({leg})" for leg in legs])
            self.assertNotIn("continue-on-error", jobs[job])
        self.assertIn("-fuse-ld=lld", jobs["test"])
        self.assertNotIn("-fuse-ld", jobs["release"])
        self.assertIn("ExtractToFile", ci_text)
        self.assertLess(
            ci_text.index(r"C:\hostedtoolcache\windows\Python\3.*\x64"),
            ci_text.index("Install MSYS2 Icarus Verilog"),
        )
        gate = jobs["ci-gate"]
        self.assertIn("needs: [docs, lint, embedded, check-windows-cross, test, test-windows, "
                      "test-macos, cosim-runners, release]", gate)
        checks = gate.partition('if [[ "$RUN_CODE" == "false" ]]; then')[2]
        fast_path, _, code_path = checks.partition("else")
        for job, result in (("test-macos", "MAC_RES"), ("check-windows-cross", "WIN_CROSS_RES"),
                            ("test", "TEST_RES"), ("test-windows", "WIN_RES"), ("embedded", "EMBEDDED_RES"),
                            ("cosim-runners", "COSIM_RES")):
            self.assertIn(f"{result}: ${{{{ needs.{job}.result }}}}", gate)
            self.assertIn(f'test "${result}" = "skipped"', fast_path)
            self.assertIn(f'test "${result}" = "success"', code_path)
        self.assertIn("scripts/tests/test_build_osdi_archive.py", ci_text)
        self.assertIn("scripts/tests/test_check_glibc_max.py", ci_text)
        self.assertIn("scripts/tests/test_sign_osdi_manifest.py", ci_text)
        self.assertIn("scripts/tests/test_cold_start_sandbox.py", jobs["lint"])
        self.assertIn("ci-gate:", ci_text)
        self.assertIn("docs_scope.py", ci_text)
        self.assertIn("docs_only_paths.txt", ci_text)
        self.assertIn("group: ${{ github.workflow }}-${{ github.ref }}", ci_text)
        self.assertIn("cancel-in-progress: ${{ github.event_name != 'push' && "
                      "!startsWith(github.ref, 'refs/heads/release/') }}", ci_text)
        self.assertIn("Add-MpPreference -ExclusionPath", ci_text)

    def test_windows_legs_only_deduplicate_release_branch_pushes(self):
        jobs = workflow_jobs((WORKFLOWS / "public-ci.yml").read_text())
        docs = jobs["docs"]
        self.assertIn("windows_legs: ${{ steps.classify.outputs.windows_legs }}", docs)
        self.assertIn("RELEASE_PUSH: ${{ github.event_name == 'push' && github.ref_type == 'branch' && "
                      "startsWith(github.ref, 'refs/heads/release/') }}", docs)
        self.assertLess(docs.index("echo 'windows_legs="), docs.index("run_code=true"))
        release, default = windows_legs(docs)
        self.assertEqual(release, ["static-release-smoke"])
        self.assertEqual(default, list(FAST_WINDOWS_LEGS))
        self.assertIn("leg: ${{ fromJson(needs.docs.outputs.windows_legs) }}", jobs["test-windows"])

    def test_cli_library_runs_in_default_public_ci(self):
        jobs = workflow_jobs((WORKFLOWS / "public-ci.yml").read_text())
        self.assertEqual(cargo_test_commands(jobs["embedded"]), [f"{TEST} -p zams-cli --lib"])
        self.assertNotIn("-p zams-cli --lib", jobs["test"])

    def test_linux_arm64_runs_detmath_with_preload(self):
        runners = workflow_jobs((WORKFLOWS / "public-ci.yml").read_text())["cosim-runners"]
        self.assertIn("cosim-runners (ubuntu-24.04-arm)", check_names({"cosim-runners": runners}))
        step, = [s for s in runners.split("\n      - ") if "-p zams-detmath" in s]
        self.assertIn("if: matrix.os == 'ubuntu-24.04-arm'\n", step)
        self.assertLess(step.index("cargo fetch --locked"), step.index(TEST))
        self.assertEqual(cargo_test_commands(step), [f"{TEST} -p zams-detmath"])

    def test_linux_test_dependencies(self):
        body = workflow_jobs((WORKFLOWS / "public-ci.yml").read_text())["test"]
        installs = [step for step in body.split("\n      - ") if "apt-get" in step]
        self.assertEqual(len(installs), 2)
        apt = "sudo apt-get -o Acquire::Retries=3"
        for prefix, packages in (("solve-", "gcc lld"), ("cli-", "gcc lld iverilog zlib1g-dev")):
            with self.subTest(prefix=prefix):
                step, = [s for s in installs if f"if: startsWith(matrix.leg, '{prefix}')\n" in s]
                self.assertEqual([line.strip() for line in step.splitlines() if "apt-get" in line], [
                    f"{apt} update", f"{apt} install -y --no-install-recommends {packages}",
                ])
        self.assertNotIn("verilator", (WORKFLOWS / "public-ci.yml").read_text())

    def test_ci_collects_test_failures(self):
        for workflow in ("public-ci.yml", "windows-full.yml"):
            jobs = workflow_jobs((WORKFLOWS / workflow).read_text())
            for job, body in jobs.items():
                with self.subTest(workflow=workflow, job=job):
                    if "    strategy:\n" in body:
                        self.assertIn("      fail-fast: false\n", body)
                    for step in body.split("\n      - "):
                        commands = matrix_commands(step)
                        for cmd in cargo_test_commands(step):
                            self.assertIn("--no-fail-fast", cmd.partition(" -- ")[0].split(), cmd)
                        if len(commands) < 2:
                            continue
                        if "shell: pwsh" in step:
                            self.assertIn("$rc = 0", step)
                            self.assertEqual(step.count("if ($LASTEXITCODE -ne 0) { $rc = $LASTEXITCODE }"),
                                             len(commands))
                            self.assertIn("exit $rc", step)
                        else:
                            self.assertIn("rc=0", step)
                            self.assertEqual(step.count("|| rc=$?"), len(commands))
                            self.assertIn('exit "$rc"', step)

    def test_windows_cross_checks_all_targets_on_code_runs(self):
        jobs = workflow_jobs((WORKFLOWS / "public-ci.yml").read_text())
        cross = jobs["check-windows-cross"]
        self.assertIn("runs-on: ubuntu-24.04", cross)
        self.assertIn("needs: [docs]", cross)
        self.assertIn("if: ${{ github.repository == 'ds54e/zams' && !cancelled() && "
                      "needs.docs.result == 'success' && needs.docs.outputs.run_code != 'false' }}", cross)
        target = "x86_64-pc-windows-msvc"
        self.assertEqual(re.findall(r"^ +(?:- )?run: (.+)$", cross, re.MULTILINE), [
            "rustup toolchain install 1.100.0 --profile minimal && rustup default 1.100.0",
            f"rustup target add {target}",
            "cargo fetch --locked",
            f"env -u RUSTFLAGS cargo check --offline --locked --workspace --all-targets --target {target}",
        ])

    def test_public_runner_and_smoke_caches(self):
        jobs = workflow_jobs((WORKFLOWS / "public-ci.yml").read_text())
        pin = "actions/cache@55cc8345863c7cc4c66a329aec7e433d2d1c52a9"
        for job, target in (("cosim-runners", "tools/zams-cosim-*/target"), ("release", "target/release/build")):
            with self.subTest(job=job):
                body = jobs[job]
                self.assertLess(body.index(pin), body.index("cargo fetch"))
                cache = body.split(pin)[1].split("\n      - ")[0]
                self.assertIn("~/.cargo/registry/cache", cache)
                self.assertIn(target, cache)
        runners = jobs["cosim-runners"]
        self.assertIn("tools/zams-cosim-{runner-core,celox}", runners)
        self.assertIn("ZAMS_REQUIRE_CELOX:", runners)
        self.assertIn("ZAMS_CELOX_RUNNER:", runners)
        self.assertNotIn("ZAMS_REQUIRE_VERYL", runners)
        self.assertNotIn("ZAMS_VERYL_RUNNER", runners)
        standalone, root = [step for step in runners.split("\n      - ") if pin in step]
        self.assertNotIn("crates/", standalone)
        self.assertNotIn("target/debug/", standalone)
        self.assertNotIn("tools/", root)
        self.assertIn("hashFiles('Cargo.lock', 'crates/zams-*/src/**')", root)
        for path in ("deps", "build", ".fingerprint"):
            self.assertIn(f"target/debug/{path}\n", root)
        self.assertNotIn("actions/cache", (WORKFLOWS / "release.yml").read_text())

    def test_release_build_and_package_matrices(self):
        release = (WORKFLOWS / "release.yml").read_text()
        jobs = workflow_jobs(release)
        self.assertNotIn("actions/cache", release)
        self.assertNotIn("continue-on-error", release)
        self.assertEqual(release.count("manylinux_2_28_"), 2)
        for job in ("preflight", "build", "package-cosim-runners", "publish"):
            checkout, = [s for s in jobs[job].split("\n      - ") if "uses: actions/checkout@" in s]
            self.assertIn("persist-credentials: false", checkout)

        build = jobs["build"]
        package = jobs["package-cosim-runners"]
        self.assertIn("needs: [preflight, build, promote-fetch]", package)
        for job, axes in ((build, ["package", "platform", "exclude", "include"]), (package, ["platform"])):
            self.assertIn("runs-on: ${{ matrix.platform.runner }}", job)
            matrix = job.split("      matrix:\n")[1].split("    runs-on:")[0]
            self.assertEqual(re.findall(r"^        ([\w-]+):", matrix, re.MULTILINE), axes)
            self.assertEqual(matrix.count("          - "), 5 if job == build else 3)
        matrix = build.split("      matrix:\n")[1].split("    runs-on:")[0]
        shared, extra = matrix.split("        include:\n")
        packages = re.search(r"package: \[(.+)\]", shared)[1].split(", ")
        self.assertEqual(packages, ["cli", "cosim-celox", "cosim-xezim"])
        self.assertIn("- &windows\n            os: windows\n", shared)
        self.assertIn("exclude:\n          - package: cosim-xezim\n            platform: *windows\n", shared)
        platforms = re.findall(r"- (?:&windows\n +)?os: (\w+)\n +arch: (\w+)\n"
                               r"(?: +manylinux_image: \S+\n)? +runner: ([\w.-]+)", shared)
        self.assertEqual(platforms, [
            ("linux", "x86_64", "ubuntu-24.04"),
            ("linux", "aarch64", "ubuntu-24.04-arm"),
            ("windows", "x86_64", "windows-latest"),
        ])
        self.assertEqual(re.findall(r"- {os: (\w+), arch: (\w+), runner: ([\w.-]+)}", package), platforms)
        included = re.findall(r"- package: (\S+)\n +platform:\n +os: (\w+)\n +arch: (\w+)\n +runner: (\S+)", extra)
        self.assertEqual(included, [("cli", "macos", "aarch64", "macos-15")])
        self.assertEqual(len(packages) * len(platforms) - 1 + len(included), 9)

    def test_release_build_passes_commit_to_linux_container(self):
        build = workflow_jobs((WORKFLOWS / "release.yml").read_text())["build"]
        env = re.search(r"^    env:\n((?:      .+\n)+)", build, re.MULTILINE)
        self.assertIsNotNone(env)
        self.assertIn("      ZAMS_BUILD_SHA: ${{ github.sha }}", env[1].splitlines())
        docker, = [line for line in build.replace("\\\n", " ").splitlines()
                   if line.strip().startswith("docker run ") and "scripts/build_linux_release.sh" in line]
        args = shlex.split(docker)
        options = args[:args.index("$MANYLINUX_IMAGE")]
        self.assertIn(("-e", "ZAMS_BUILD_SHA"), zip(options, options[1:]))
        self.assertIn(("-e", "RELEASE_REQUIRE_GIT_SHA=1"), zip(options, options[1:]))

    @unittest.skipUnless(os.name == "posix" and shutil.which("rustc"), "requires rustc and a POSIX git shim")
    def test_release_build_rejects_missing_commit(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            build = root / "build-script"
            subprocess.run(["rustc", "--edition=2021", SCRIPTS.parent / "crates/zams-cli/build.rs",
                            "-o", build], check=True)
            git = root / "git"
            git.write_text("#!/bin/sh\nexit 128\n")
            git.chmod(0o755)

            def run(sha, required="1"):
                env = dict(os.environ, PATH=tmp, TARGET="x86_64-unknown-linux-gnu",
                           ZAMS_BUILD_SHA=sha, RELEASE_REQUIRE_GIT_SHA=required)
                return subprocess.run([build], cwd=tmp, env=env, text=True, capture_output=True)

            for sha in ("", "0" * 40, "a" * 39, "g" * 40, "a" * 41):
                with self.subTest(sha=sha):
                    failure = run(sha)
                    self.assertNotEqual(failure.returncode, 0)
                    self.assertIn("requires a valid", failure.stderr)
                    self.assertNotIn("BUILD_GIT_SHA=", failure.stdout)
            archive = run("", "0")
            self.assertEqual(archive.returncode, 0)
            self.assertNotIn("BUILD_GIT_SHA=", archive.stdout)
            self.assertIn("cargo:rustc-env=ZAMS_GIT_DIRTY=unknown", archive.stdout)
            self.assertIn("cargo:rustc-env=BUILD_GIT_DIRTY_JSON=null", archive.stdout)
            valid = run("a" * 40)
            self.assertEqual(valid.returncode, 0, valid.stderr)
            self.assertIn("cargo:rustc-env=BUILD_GIT_SHA=" + "a" * 40, valid.stdout)
            self.assertIn("cargo:rustc-env=ZAMS_GIT_DIRTY=unknown", valid.stdout)
            self.assertIn("cargo:rustc-env=BUILD_GIT_DIRTY_JSON=null", valid.stdout)
            self.assertIn("cargo:rerun-if-env-changed=RELEASE_REQUIRE_GIT_SHA", valid.stdout)

    @unittest.skipUnless(shutil.which("cargo") and shutil.which("git"), "requires Cargo and Git")
    def test_incremental_build_tracks_linked_worktree(self):
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp) / "repo"
            cli = Path("crates/zams-cli")
            (repo / cli / "src").mkdir(parents=True)
            shutil.copyfile(SCRIPTS.parent / cli / "build.rs", repo / cli / "build.rs")
            (repo / cli / "Cargo.toml").write_text(
                '[package]\nname = "probe"\nversion = "1.0.0"\nedition = "2021"\n')
            (repo / cli / "src/main.rs").write_text(
                'fn main() { println!("{} {}", env!("BUILD_GIT_SHA"), env!("ZAMS_GIT_DIRTY")); }')
            (repo / "tracked file").write_text("original")
            work = Path(tmp) / "linked"
            env = dict(os.environ, CARGO_TARGET_DIR=str(Path(tmp) / "target"),
                       ZAMS_BUILD_SHA="a" * 40, RELEASE_REQUIRE_GIT_SHA="1")

            def git(cwd, *args):
                return subprocess.check_output(["git", *args], cwd=cwd, env=env, text=True,
                                               stderr=subprocess.PIPE).strip()

            git(repo, "init")
            git(repo, "add", ".")
            git(repo, "-c", "user.name=Test", "-c", "user.email=test@example.org",
                "commit", "-m", "initial")
            sha = git(repo, "rev-parse", "HEAD")
            git(repo, "worktree", "add", "--detach", work)

            def check(state):
                output = subprocess.check_output(["cargo", "run", "--offline", "--quiet"],
                                                 cwd=work / cli, env=env, text=True)
                self.assertEqual(output.strip(), f"{sha} {state}")

            (work / "untracked").write_text("ignore")
            check("false")
            (work / "tracked file").write_text("modified")
            check("true")
            git(work, "restore", "tracked file")
            check("false")
            git(work, "add", "untracked")
            check("true")
            git(work, "restore", "--staged", "untracked")
            check("false")

    def test_release_runner_toolchains_are_isolated(self):
        build = workflow_jobs((WORKFLOWS / "release.yml").read_text())["build"]
        self.assertIn("PACKAGE: ${{ matrix.package }}", build)
        self.assertIn('scripts/build_linux_release.sh "$PACKAGE"', build)
        self.assertIn('echo "RUSTFLAGS=-C target-feature=+crt-static"', build)
        self.assertIn("CARGO_TARGET_X86_64_PC_WINDOWS_MSVC_LINKER=$(cygpath -w", build)
        self.assertIn("Missing MSVC x64 linker", build)
        linux = (SCRIPTS / "build_linux_release.sh").read_text()
        self.assertIn('--default-toolchain "$1"', linux)
        self.assertIn('rustc +"$1" -Vv > rustc-version.txt', linux)
        self.assertNotIn("rustup toolchain install", linux)
        setup = build.split('if [[ "$PACKAGE" == "cosim-celox" ]]; then\n')[1].split("          fi\n")[0]
        celox, cli = setup.split("          else\n")
        self.assertEqual(build.count("rustup toolchain install"), 2)
        self.assertEqual(build.count("cargo "), 2)
        for version, install in (("1.100.0", cli), ("1.100.1", celox)):
            self.assertIn(f"rustup toolchain install {version} --profile minimal", install)
            self.assertIn(f"rustc +{version} -Vv > rustc-version.txt", install)
        command = ("cargo +1.100.1 build --release --locked --manifest-path "
                   "tools/zams-cosim-celox/Cargo.toml --bin celox-cosim")
        native, = [s for s in build.split("\n      - ") if command in s]
        self.assertIn("if: matrix.platform.os == 'windows' && matrix.package == 'cosim-celox'", native)
        case = linux.split("  cosim-celox)\n")[1].split("    ;;")[0]
        self.assertEqual(re.findall(r"install_rust (\S+)", case), ["1.100.1"])
        self.assertEqual(re.findall(r"^ +(cargo .*)$", case, re.MULTILINE), [command])
        self.assertIn("scripts/check_glibc_max.py tools/zams-cosim-celox/target/release/celox-cosim", case)
        self.assertNotIn("xezim", case)
        case = linux.split("  cosim-xezim)\n")[1].split("    ;;")[0]
        self.assertIn("install_rust 1.100.0", case)
        self.assertLess(case.index("export CARGO_PROFILE_RELEASE_DEBUG=0"),
                        case.index("tools/zams-cosim-xezim/build.sh"))
        self.assertIn('scripts/check_glibc_max.py "$RUNNER_TEMP/zams-xezim"', case)
        self.assertIn('target/release/xezim-LICENSE', case)
        xezim = (SCRIPTS.parent / "tools/zams-cosim-xezim/build.sh").read_text()
        self.assertIn("cargo +1.100.0 build --release --bin xezim", xezim)
        for target in ("X86_64", "AARCH64"):
            self.assertIn(f"export CARGO_TARGET_{target}_UNKNOWN_LINUX_GNU_LINKER=cc", xezim)
        self.assertIn('git apply --index "$tools"/*.patch', xezim)
        self.assertIn('"$tools/check-rtl.sh" "$RUNNER_TEMP/zams-xezim"', xezim)

    def test_xezim_smokes_use_the_pin(self):
        for workflow in ("public-ci.yml", "release.yml"):
            text = (WORKFLOWS / workflow).read_text()
            self.assertIn("version=$(jq -er .version tools/zams-cosim-xezim/PIN.json)", text)
            self.assertIn('"xezim version $version"', text)
            self.assertNotRegex(text, r"(?:xezim version|auto-selected xezim) [0-9]+\.")
        public = (WORKFLOWS / "public-ci.yml").read_text()
        self.assertIn("xezim_rtl::", public)
        self.assertIn('grep -Fx "zams: auto-selected xezim $version"', public)

    @unittest.skipUnless(all(map(shutil.which, ("bash", "jq", "sha256sum"))), "requires Bash, jq and sha256sum")
    def test_xezim_cache_tracks_every_patch(self):
        with tempfile.TemporaryDirectory() as tmp:
            tools = Path(tmp) / "tools/zams-cosim-xezim"
            shutil.copytree(SCRIPTS.parent / "tools/zams-cosim-xezim", tools)

            def key():
                return subprocess.check_output(["bash", tools / "cache.sh", "--key"], cwd=tmp,
                                               env=dict(os.environ, RUNNER_OS="Linux", RUNNER_ARCH="ARM64"))

            original = key()
            extra = tools / "another fix.patch"
            extra.write_text("first")
            added = key()
            extra.write_text("second")
            self.assertEqual(len({original, added, key()}), 3)
            extra.unlink()
            self.assertEqual(key(), original)

    def test_release_intermediate_artifact_isolation_and_smoke(self):
        jobs = workflow_jobs((WORKFLOWS / "release.yml").read_text())
        build = jobs["build"]
        package = jobs["package-cosim-runners"]
        suffix = "${{ matrix.platform.os }}-${{ matrix.platform.arch }}"
        uploads = [s for s in build.split("\n      - ") if "uses: actions/upload-artifact@" in s]
        self.assertEqual(len(uploads), 4)
        digest, = [s for s in uploads if f"name: cross-os-digest-{suffix}" in s]
        self.assertIn("if: matrix.package == 'cli'", digest)
        self.assertIn(f"path: cross-os-digest-{suffix}.txt", digest)
        self.assertIn("if-no-files-found: error", digest)
        self.assertIn('--digest-target "$TARGET_OS-$ARCH"', build)
        cli, = [s for s in uploads if f"name: release-cli-{suffix}" in s]
        self.assertIn("if: matrix.package == 'cli'", cli)
        self.assertIn("path: dist/", cli)
        intermediate, = [s for s in uploads if "name: intermediate-${{ matrix.package }}-" + suffix in s]
        self.assertIn("if: matrix.package != 'cli'", intermediate)
        self.assertIn("path: intermediate/", intermediate)
        self.assertIn("if-no-files-found: error", intermediate)
        self.assertNotIn("dist/", intermediate)
        self.assertIn('cosim_release.py pack "$PACKAGE" "$TARGET_OS-$ARCH" "$SOURCE_SHA"', build)
        for job in (build, package):
            self.assertIn("SOURCE_SHA: ${{ github.sha }}", job)
        downloads = [s for s in package.split("\n      - ") if "uses: actions/download-artifact@" in s]
        self.assertEqual(len(downloads), 3)
        promoted, = [s for s in downloads if f"name: release-cosim-runners-{suffix}" in s]
        self.assertIn("if: inputs.promote_dry_run_id != ''", promoted)
        self.assertIn("path: dist", promoted)
        celox, = [s for s in downloads if f"name: intermediate-cosim-celox-{suffix}" in s]
        self.assertIn("path: intermediate/cosim-celox", celox)
        xezim, = [s for s in downloads if "name: intermediate-cosim-xezim-linux-${{ matrix.platform.arch }}" in s]
        self.assertIn("if: matrix.platform.os == 'linux'", xezim)
        self.assertIn("path: intermediate/cosim-xezim", xezim)
        self.assertNotIn("pattern:", package)
        self.assertNotIn("cargo ", package)
        upload, = [s for s in package.split("\n      - ") if "uses: actions/upload-artifact@" in s]
        self.assertIn(f"name: release-cosim-runners-{suffix}", upload)
        self.assertIn("if: inputs.promote_dry_run_id == ''", upload)
        self.assertIn("path: dist/", upload)
        self.assertIn("if-no-files-found: error", upload)
        verify = package.index('cosim_release.py unpack "$TARGET_OS-$ARCH" "$SOURCE_SHA"')
        self.assertNotIn("cosim-veryl", package)
        self.assertLess(package.index("name: intermediate-cosim-celox-"), verify)
        self.assertLess(package.index("name: intermediate-cosim-xezim-"), verify)
        self.assertLess(verify, package.index("chmod +x runners/zams-xezim"))
        smoke = package[verify:package.index("actions/upload-artifact")]
        for marker in ("diff -r bundle unpacked", "unpacked/zams-xezim -s inverter inverter.sv",
                       "unpacked/zams-xezim -V", "tools/zams-cosim-xezim/check-rtl.sh unpacked/zams-xezim",
                       "tools/zams-cosim-celox/tests/hdl/bench.veryl",
                       'bin="unpacked/zams-celox-cosim$ext"', "ZAMS_COSIM_RUNNER_V4", "--protocol", "--stdio",
                       "input=digest", "--engine interp", "cmp default.txt interp.txt", "--engine jit",
                       "cmp default.txt jit.txt", "run: *checksum-archive"):
            self.assertIn(marker, smoke)
        self.assertEqual(jobs["verify"].count("actions/download-artifact@"), 2)
        self.assertIn("pattern: cross-os-digest-*\n", jobs["verify"])
        self.assertIn("pattern: release-*\n", jobs["verify"])
        self.assertIn("- *download-archives\n      - *verify-archives", jobs["publish"])

    def test_release_dispatch_can_only_verify(self):
        """A dispatch without a source run stays a cold dry run, even on a tag."""
        release = (WORKFLOWS / "release.yml").read_text()
        triggers = release.split("\non:\n")[1].split("\n\n")[0]
        self.assertEqual(re.findall(r"^  (\S+):", triggers, re.M), ["workflow_dispatch"])
        self.assertEqual(re.findall(r"^      (\w+):", triggers, re.M), ["promote_dry_run_id", "promote_tag"])
        self.assertNotIn("github.event_name == 'push'", release)
        self.assertNotIn("GITHUB_REF_NAME", release)
        for field in ("promote_dry_run_id", "promote_tag"):
            self.assertRegex(release, rf"      {field}:\n +description: .*\n +type: string\n"
                                      r" +required: false\n +default: ''")
        jobs = workflow_jobs(release)
        self.assertEqual(release.count("contents: write"), 1)
        publish = jobs["publish"]
        self.assertIn("if: inputs.promote_dry_run_id == ''", jobs["build"])
        self.assertIn("if: github.event_name == 'workflow_dispatch' && inputs.promote_dry_run_id != ''",
                      jobs["promote-fetch"])
        self.assertIn("!cancelled() && needs.preflight.result == 'success' && needs.verify.result == 'success' &&",
                      publish)
        self.assertIn("github.event_name == 'workflow_dispatch' && inputs.promote_dry_run_id != '' "
                      "&& inputs.promote_tag != ''", publish)
        self.assertIn("needs: [preflight, verify]", publish)
        self.assertIn("permissions:\n      contents: write", publish)
        self.assertIn("gh release create", publish)
        self.assertNotIn("gh release", release.split("\n  publish:\n")[0])
        self.assertNotIn("secrets.", release.split("\n  publish:\n")[0])
        self.assertIn("needs: [preflight, package-cosim-runners, linux-smoke]", jobs["verify"])
        self.assertIn("needs.package-cosim-runners.result == 'success' && needs.linux-smoke.result == 'success'",
                      jobs["verify"])
        self.assertIn("release_tag: ${{ steps.tag.outputs.release_tag }}", jobs["preflight"])
        for job in ("build", "promote-fetch", "package-cosim-runners", "linux-smoke", "verify", "publish"):
            with self.subTest(job=job):
                self.assertIn("RELEASE_TAG: ${{ needs.preflight.outputs.release_tag }}", jobs[job])
                self.assertNotIn("GITHUB_REF_NAME", jobs[job])
        for job in ("build", "package-cosim-runners"):
            self.assertEqual(jobs[job].count("tag=$RELEASE_TAG"), 1)
        self.assertIn("expected_ver=${RELEASE_TAG#v}", jobs["linux-smoke"])
        self.assertIn("sha256sum --check --strict SHA256SUMS", jobs["verify"])
        self.assertIn("- *verify-archives", publish)

    def test_release_permissions_and_promotion_dependencies(self):
        release = (WORKFLOWS / "release.yml").read_text()
        self.assertNotIn("actions/cache", release.lower())
        self.assertIn("\npermissions:\n  contents: read\n\n", release)
        jobs = workflow_jobs(release)
        for job, body in jobs.items():
            with self.subTest(job=job):
                expected = "      contents: " + ("write" if job == "publish" else "read") + "\n"
                if job in ("promote-fetch", "verify", "publish"):
                    expected += "      actions: read\n"
                self.assertEqual(re.findall(r"^    permissions:\n((?:      .*\n)+)", body, re.M), [expected])
        fetch = jobs["promote-fetch"]
        self.assertIn("needs: preflight", fetch)
        self.assertIn("persist-credentials: false", fetch)
        self.assertIn("PROMOTE_DRY_RUN_ID: ${{ inputs.promote_dry_run_id }}", fetch)
        self.assertIn("WORKFLOW_SHA: ${{ github.workflow_sha }}", fetch)
        self.assertLess(fetch.index("python3 scripts/verify_release_promotion.py"), fetch.index("upload-artifact"))
        self.assertNotIn("download-artifact", fetch)
        package = jobs["package-cosim-runners"]
        for job in (package, jobs["linux-smoke"]):
            self.assertIn("needs: [preflight, build, promote-fetch]", job)
        self.assertIn("if: &inputs-ready >-\n      !cancelled() && needs.preflight.result == 'success' &&", package)
        self.assertIn("needs.build.result == 'success' && needs.promote-fetch.result == 'skipped' && "
                      "inputs.promote_dry_run_id == ''", package)
        self.assertIn("needs.build.result == 'skipped' && needs.promote-fetch.result == 'success' && "
                      "inputs.promote_dry_run_id != ''", package)
        self.assertIn("if: *inputs-ready", jobs["linux-smoke"])
        publish = jobs["publish"]
        self.assertIn("    concurrency:\n"
                      "      group: release-publish-${{ needs.preflight.outputs.release_tag }}\n"
                      "      cancel-in-progress: false\n", publish)
        self.assertLess(publish.index("*verify-archives"), publish.index("sign_osdi_manifest.sh"))
        self.assertIn("verify_release_promotion.py --check-refs", publish)
        for operation in ("create", "edit"):
            self.assertIn(f"check_promotion_refs\n          gh release {operation}", publish)
        self.assertIn("--draft --verify-tag", publish)

    @unittest.skipUnless(shutil.which("bash"), "tag check requires Bash")
    def test_release_tag_uses_workspace_for_dispatch_and_validates_promotion(self):
        preflight = workflow_jobs((WORKFLOWS / "release.yml").read_text())["preflight"]
        script = textwrap.dedent(preflight.split("        id: tag\n        run: |\n")[1].split("\n      - ")[0])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "Cargo.toml").write_text('[workspace.package]\nversion = "1.2.3"\n')
            (root / "VERSION").write_bytes(b"1.2.3")
            output = root / "output"
            for event, ref, run_id, tag, expected in (
                ("workflow_dispatch", "main", "", "", "v1.2.3-rc.0"),
                ("workflow_dispatch", "v9.9.9", "", "", "v1.2.3-rc.0"),
                ("workflow_dispatch", "main", "", "v1.2.3", "v1.2.3-rc.0"),
                ("workflow_dispatch", "main", "42", "v1.2.3", "v1.2.3"),
                ("workflow_dispatch", "main", "42", "", None),
                ("workflow_dispatch", "main", "42", "v1.2.3-rc.0", None),
                ("workflow_dispatch", "main", "42", "v1.2.4", None),
                ("workflow_dispatch", "main", "42", "v1.2.3\nx=1", None),
                ("workflow_dispatch", "v1.2.3", "42", "v1.2.3-beta", None),
            ):
                with self.subTest(event=event, ref=ref, run_id=run_id, tag=tag):
                    output.write_text("")
                    env = dict(os.environ, GITHUB_EVENT_NAME=event, GITHUB_REF_NAME=ref, GITHUB_OUTPUT=str(output),
                               PROMOTE_DRY_RUN_ID=run_id, PROMOTE_TAG=tag)
                    result = subprocess.run(["bash", "-c", script], cwd=root, env=env, capture_output=True)
                    self.assertEqual(result.returncode == 0, expected is not None, result.stderr)
                    self.assertEqual(output.read_text(), f"release_tag={expected}\n" if expected else "")

    @unittest.skipUnless(shutil.which("bash"), "digest verification needs Bash")
    def test_digest_fan_in_requires_four_matching_target_files(self):
        verify = workflow_jobs((WORKFLOWS / "release.yml").read_text())["verify"]
        step = verify.split("Compare all four cross-OS digests\n")[1].split("\n      - ")[0]
        script = textwrap.dedent(step.split("run: |\n")[1])
        with tempfile.TemporaryDirectory() as tmp:
            def check(ok):
                result = subprocess.run(["bash", "-ec", script], cwd=tmp, capture_output=True)
                self.assertEqual(result.returncode == 0, ok, result.stderr)

            root = Path(tmp) / "digests"
            root.mkdir()
            check(False)
            for target in ("linux-x86_64", "linux-aarch64", "macos-aarch64", "windows-x86_64"):
                directory = root / f"cross-os-digest-{target}"
                directory.mkdir()
                path = directory / (directory.name + ".txt")
                path.write_bytes(("a" * 64 + "  " + target + "\n").encode())
                check(target == "windows-x86_64")
            valid = path.read_bytes()
            for bad in (b"", valid.replace(b"a" * 64, b"b" * 64), b"g" * 64 + valid[64:],
                        valid.replace(b"windows", b"linux"), valid + valid):
                with self.subTest(bad=bad):
                    path.write_bytes(bad)
                    check(False)
            path.write_bytes(valid)
            (root / "cross-os-digest-extra").mkdir()
            check(False)

    @unittest.skipUnless(sys.platform.startswith("linux"), "exercise the Linux setup action")
    def test_setup_installs_the_published_linux_companions(self):
        action = (WORKFLOWS.parent / "actions/setup-zams/action.yml").read_text()
        script = textwrap.dedent(action.split("      run: |\n", 1)[1])
        tag = "v1.2.3"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "github-path"
            with (root / "SHA256SUMS").open("w") as sums:
                for package, commands in [
                    ("zams", {"zams": 'test "$1" = --version && echo "zams 1.2.3"'}),
                    ("zams-cosim-runners", {
                        "zams-celox-cosim": 'test "$1" = --protocol && echo ZAMS_COSIM_RUNNER_V4',
                        "zams-xezim": 'test "$1" = -V && echo "xezim 0.12.0"',
                    }),
                ]:
                    asset = root / f"{package}-{tag}-linux-x86_64.tar.gz"
                    with tarfile.open(asset, "w:gz") as archive:
                        for name, command in commands.items():
                            data = f"#!/bin/sh\n{command}\n".encode()
                            entry = tarfile.TarInfo(name)
                            entry.mode, entry.size = 0o755, len(data)
                            archive.addfile(entry, io.BytesIO(data))
                    print(hashlib.sha256(asset.read_bytes()).hexdigest(), asset.name, sep="  ", file=sums)
            # Serve local archives while exercising the action's own checks and extraction.
            script = 'curl() { local url=${!#}; cp "$RUNNER_TEMP/${url##*/}" .; }\n' + script
            env = dict(os.environ, RUNNER_TEMP=tmp, RUNNER_OS="Linux", RUNNER_ARCH="X64",
                       GITHUB_PATH=str(path), TAG=tag, COSIM_RUNNERS="true", PIN="")
            result = subprocess.run(["bash", "-c", script], env=env, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn(b"xezim 0.12.0", result.stdout)
            self.assertEqual({p.name for p in Path(path.read_text().strip()).iterdir()},
                             {"zams", "zams-celox-cosim", "zams-xezim"})

    @unittest.skipUnless(shutil.which("bash") and shutil.which("sha256sum"), "verification needs Bash and sha256sum")
    def test_dispatch_verifies_exactly_seven_archives_and_their_checksums(self):
        verify = workflow_jobs((WORKFLOWS / "release.yml").read_text())["verify"]
        script = textwrap.dedent(verify.split("      - &verify-archives")[1].split("        run: |\n")[1])
        tag = "v1.2.3-rc.0"
        with tempfile.TemporaryDirectory() as tmp:
            # Archive verification must ignore modules on the caller's Python path.
            (Path(tmp) / "tarfile.py").write_text("raise RuntimeError('shadow tarfile')\n")
            env = dict(os.environ, RELEASE_TAG=tag, PYTHONPATH=tmp)
            root = Path(tmp) / "dist"
            root.mkdir()
            common = ["LICENSE", "THIRD_PARTY_NOTICES.md", "crates/zams-detmath/LICENSE-libm.txt"]
            common += ["LICENSES/" + p.name for p in (SCRIPTS.parent / "LICENSES").glob("*.txt")]

            def pack(asset, extra=()):
                # Recompute the sidecar even for canaries so only the member check can catch them.
                names = common + list(extra)
                ext = ".exe" if asset.suffix == ".zip" else ""
                if asset.name.startswith("zams-cosim-runners-"):
                    names.append("zams-celox-cosim" + ext)
                    if not ext:
                        names.extend(["zams-xezim", "xezim-cache-key", "LICENSES/xezim/LICENSE"])
                else:
                    names.append("zams" + ext)
                if ext:
                    with zipfile.ZipFile(asset, "w") as archive:
                        for name in names:
                            archive.writestr(name, b"fixture")
                else:
                    with tarfile.open(asset, "w:gz") as archive:
                        licenses = tarfile.TarInfo("LICENSES")
                        licenses.type = tarfile.DIRTYPE
                        archive.addfile(licenses)
                        for name in names:
                            archive.addfile(tarfile.TarInfo(name))
                digest = hashlib.sha256(asset.read_bytes()).hexdigest()
                (root / f"{asset.name}.sha256").write_text(f"{digest}  {asset.name}\n")

            shared = ("linux-x86_64.tar.gz", "linux-aarch64.tar.gz", "windows-x86_64.zip")
            for package, platforms in (("zams", (*shared, "macos-aarch64.tar.gz")), ("zams-cosim-runners", shared)):
                for platform in platforms:
                    pack(root / f"{package}-{tag}-{platform}")

            def check(success, rejected=None):
                sums = root / "SHA256SUMS"
                sums.unlink(missing_ok=True)
                result = subprocess.run(["bash", "-c", script], cwd=root, env=env, capture_output=True)
                self.assertEqual(result.returncode == 0, success, result.stderr)
                if success:
                    self.assertEqual(len(sums.read_text().splitlines()), 7)
                    self.assertEqual(result.stdout.count(b"archive members OK"), 7)
                if rejected:
                    self.assertIn(rejected.encode(), result.stderr)

            check(True)
            for asset in sorted(root.glob("zams-*")):
                if asset.suffix == ".sha256":
                    continue
                with self.subTest(asset=asset.name):
                    pack(asset, ["LICENSES/canary.osdi"])
                    check(False, "forbidden model or shared library 'LICENSES/canary.osdi'")
                    pack(asset)
            cli = root / f"zams-{tag}-linux-x86_64.tar.gz"
            for member in ("model.so", "model.dylib", "model.DLL", "model.so.1", "model.bin", "zams"):
                with self.subTest(member=member):
                    pack(cli, [member])
                    check(False, repr(member))
            pack(cli)
            extra = root / "unexpected.zip"
            extra.touch()
            check(False)
            extra.unlink()
            arm = root / f"zams-cosim-runners-{tag}-linux-aarch64.tar.gz"
            pack(arm, ["zams-veryl-cosim"])
            check(False, "zams-veryl-cosim")
            pack(arm)
            leaked = root / "intermediate-cosim-celox-linux-aarch64.tar.gz"
            arm.rename(leaked)
            check(False)
            leaked.rename(arm)
            sidecar = root / f"{arm.name}.sha256"
            original = sidecar.read_bytes()
            sidecar.write_bytes(b"0" * 64 + original[64:])
            check(False)
            sidecar.write_bytes(original)
            runner = root / f"zams-cosim-runners-{tag}-windows-x86_64.zip"
            runner.write_bytes(b"corrupt")
            check(False)
            runner.unlink()
            check(False)

    def test_release_verifies_complete_runs_after_build(self):
        public = workflow_jobs((WORKFLOWS / "public-ci.yml").read_text())
        needs = re.search(r"needs: \[(.+)\]", public["ci-gate"])[1].split(", ")
        self.assertCountEqual(needs, set(public) - {"ci-gate"})
        release_legs, _ = windows_legs(public["docs"])
        windows = workflow_jobs((WORKFLOWS / "windows-full.yml").read_text())
        self.assertEqual(release_ci.REQUIRED, {
            "public-ci.yml": set(check_names(public, release_legs)),
            "windows-full.yml": set(check_names(windows)) - {"prior-run"},
        })

        text = (WORKFLOWS / "release.yml").read_text()
        self.assertIn("concurrency:\n  group: ${{ github.workflow }}-${{ github.ref }}\n"
                      "  cancel-in-progress: false\n", text)
        release = workflow_jobs(text)
        self.assertIn("needs: preflight", release["build"])
        self.assertNotIn("gh api", release["preflight"])
        self.assertNotIn("require-ci", release["preflight"])
        self.assertIn("python3 scripts/workspace_lock.py", release["preflight"])
        fetch = release["promote-fetch"]
        gate = fetch.split("- &require-ci\n")[1].split("\n      - ")[0]
        self.assertIn("timeout-minutes: 25", gate)
        self.assertIn("GH_TOKEN: ${{ github.token }}", gate)
        self.assertIn("PROMOTE_DRY_RUN_ID: ${{ inputs.promote_dry_run_id }}", gate)
        self.assertIn("run: python3 scripts/verify_release_ci.py", gate)
        self.assertLess(fetch.index("&require-ci"), fetch.index("verify_release_promotion.py"))
        for job in ("verify", "publish"):
            self.assertLess(release[job].index("persist-credentials: false"), release[job].index("- *require-ci"))
        self.assertLess(release["publish"].index("- *require-ci"), release["publish"].index("sign_osdi_manifest.sh"))

    def test_release_checks_each_run_and_all_job_pages(self):
        sha = "a" * 40
        public = dict(id=1, head_sha=sha, head_repository={"full_name": "ds54e/zams"}, head_branch="main",
                      status="completed", conclusion="success", event="push", path=".github/workflows/public-ci.yml")
        full = dict(public, id=2, event="schedule", path=".github/workflows/windows-full.yml")

        def check(workflow, runs, results, passed):
            responses = {f"workflows/{workflow}/runs?head_sha={sha}": [{"workflow_runs": [run]} for run in runs]}
            for run_id, jobs in results.items():
                responses[f"runs/{run_id}/jobs?filter=latest"] = [{"jobs": jobs[:2]}, {"jobs": jobs[2:]}]

            def gh(command):
                self.assertEqual(command[:-1], ["gh", "api", "--paginate", "--slurp"])
                prefix = "repos/ds54e/zams/actions/"
                self.assertTrue(command[-1].startswith(prefix) and command[-1].endswith("&per_page=100"))
                return json.dumps(responses[command[-1].removeprefix(prefix).removesuffix("&per_page=100")])

            with mock.patch.object(subprocess, "check_output", gh), contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(release_ci.check_run(workflow, sha)[0], passed)

        for workflow, run in (("public-ci.yml", public), ("windows-full.yml", full)):
            jobs = [dict(name=name, conclusion="success") for name in sorted(release_ci.REQUIRED[workflow])]
            results = {run["id"]: jobs}
            check(workflow, [run], results, True)
            check(workflow, [dict(run, event="workflow_dispatch")], results, True)
            for change in (dict(head_sha="b" * 40), dict(head_branch="topic"), dict(head_branch=None),
                           dict(head_repository={"full_name": "other/zams"}), dict(head_repository=None),
                           dict(path=".github/workflows/other.yml"), dict(event="pull_request"),
                           dict(status="in_progress"), dict(conclusion="failure"), dict(conclusion="skipped")):
                with self.subTest(workflow=workflow, change=change):
                    check(workflow, [dict(run, **change)], {}, False)
            for job in jobs:
                with self.subTest(workflow=workflow, job=job["name"]), mock.patch.dict(job, conclusion="skipped"):
                    check(workflow, [run], results, False)
            # Successes split between two runs at the same SHA cannot satisfy the gate.
            runs = [dict(run, id=3), run]
            check(workflow, runs, {3: jobs[:2], run["id"]: jobs[2:]}, False)
            check(workflow, runs, {3: jobs[:2], **results}, True)

        for event in ("push", "workflow_dispatch"):
            run = dict(public, event=event, head_branch="release/v1")
            self.assertTrue(release_ci.matches(run, "public-ci.yml", sha))
        for event in ("push", "schedule", "workflow_dispatch"):
            run = dict(full, event=event, head_branch="release/v1")
            self.assertTrue(release_ci.matches(run, "windows-full.yml", sha))
        self.assertTrue(release_ci.matches(dict(full, event="push"), "windows-full.yml", sha))
        self.assertFalse(release_ci.matches(dict(full, event="push", head_branch="topic"), "windows-full.yml", sha))
        self.assertFalse(release_ci.matches(dict(full, event="pull_request", head_branch="release/v1"), "windows-full.yml", sha))

    def test_release_ci_polling_has_one_deadline_and_no_promotion_wait(self):
        sha = "a" * 40
        passed, active, failed, missing = (True, 0, 0), (False, 1, 0), (False, 0, 1), (False, 0, 0)

        def exercise(public, full, seconds, error=None, wait=True):
            clock = 0

            def sleep(delay):
                nonlocal clock
                self.assertEqual(delay, 30)
                clock += delay
                self.assertLessEqual(clock, 1500)

            def status(workflow, commit):
                self.assertEqual(commit, sha)
                return (public if workflow == "public-ci.yml" else full)(clock)

            with mock.patch.object(release_ci, "check_run", status), mock.patch.object(release_ci, "time") as timer, \
                    contextlib.redirect_stdout(io.StringIO()):
                timer.monotonic.side_effect = lambda: clock
                timer.sleep.side_effect = sleep
                if error:
                    with self.assertRaisesRegex(ValueError, error):
                        release_ci.verify(sha, wait)
                else:
                    release_ci.verify(sha, wait)
                self.assertEqual(clock, seconds)

        exercise(lambda t: passed, lambda t: passed, 0, wait=False)
        for incomplete in (missing, active, failed):
            exercise(lambda t: passed, lambda t: incomplete, 0, "windows-full", wait=False)
        exercise(lambda t: failed, lambda t: active, 0, "public-ci")
        exercise(lambda t: active, lambda t: missing, 120, "startup grace")
        exercise(lambda t: missing if t < 120 else passed, lambda t: (False, 1, 2) if t < 180 else passed, 180)
        exercise(lambda t: active if t < 1440 else passed, lambda t: active, 1500, "Timed out")

        def transient(t):
            if t == 0:
                raise subprocess.CalledProcessError(1, "gh api")
            return passed

        exercise(transient, lambda t: passed, 30)
        with self.assertRaises(subprocess.CalledProcessError):
            exercise(transient, lambda t: passed, 0, wait=False)

    def test_windows_full_runs_all_legs_without_inputs(self):
        text = (WORKFLOWS / "windows-full.yml").read_text()
        self.assertIn("  push:\n    branches: ['release/**']\n", text)
        self.assertIn("concurrency:\n  group: ${{ github.workflow }}-${{ github.ref }}\n"
                      "  cancel-in-progress: false\n", text)
        self.assertIn("  workflow_dispatch:\n", text)
        self.assertIn("  schedule:\n    - cron: '0 18 * * *'", text)
        self.assertNotIn("inputs:", text)
        self.assertNotIn("continue-on-error", text)
        jobs = workflow_jobs(text)
        self.assertEqual(check_names(jobs), ["prior-run", *(f"test-windows ({leg})" for leg in FULL_WINDOWS_LEGS),
                                             "windows-full-gate"])
        gate = jobs["windows-full-gate"]
        self.assertIn("if: always()", gate)
        needs = re.search(r"needs: \[(.+)\]", gate)[1].split(", ")
        self.assertCountEqual(needs, set(jobs) - {"windows-full-gate"})
        for job in needs:
            self.assertIn("needs." + job + ".result", gate)
        full = jobs["test-windows"]
        self.assertIn("needs: prior-run\n    if: needs.prior-run.outputs.duplicate != 'true'", full)
        self.assertIn("runs-on: windows-latest", full)
        public = (WORKFLOWS / "public-ci.yml").read_text()
        self.assertIn("runs-on: windows-latest", workflow_jobs(public)["test-windows"])
        self.assertEqual(windows_setup(text), windows_setup(public))
        self.assertIn("CARGO_TARGET_X86_64_PC_WINDOWS_MSVC_LINKER=$msvcLink", full)
        for workflow in (text, public, (WORKFLOWS / "release.yml").read_text()):
            self.assertNotIn("lld-link", workflow)

    @unittest.skipUnless(shutil.which("bash"), "gate requires Bash")
    def test_windows_gate_rejects_all_non_success_results(self):
        gate = workflow_jobs((WORKFLOWS / "windows-full.yml").read_text())["windows-full-gate"]
        script = textwrap.dedent(gate.split("run: |\n")[1])
        for job in ("PRIOR_RUN", "TEST_WINDOWS"):
            for status in ("success", "failure", "cancelled", "skipped"):
                with self.subTest(job=job, status=status):
                    env = dict(os.environ, PRIOR_RUN="success", TEST_WINDOWS="success")
                    env[job] = status
                    result = subprocess.run(["bash", "-ec", script], env=env)
                    self.assertEqual(result.returncode == 0, status == "success")

    @unittest.skipUnless(shutil.which("bash") and shutil.which("jq"), "prior-run requires Bash and jq")
    def test_windows_full_only_skips_successful_push_dispatch_duplicates(self):
        job = workflow_jobs((WORKFLOWS / "windows-full.yml").read_text())["prior-run"]
        self.assertIn("duplicate: ${{ steps.check.outputs.duplicate }}", job)
        script = textwrap.dedent(job.split("        run: |\n")[1])
        stub = r'''
        gh() {
          case "$*" in
            *"/workflows/windows-full.yml/runs?head_sha=$GITHUB_SHA&"*) echo "$RUNS" ;;
            *"/runs/42/jobs?filter=latest&"*) echo "$JOBS" ;;
            *) return 1 ;;
          esac
        }
        '''
        sha, repo = "a" * 40, "ds54e/zams"
        push = dict(id=42, event="push", head_sha=sha, head_branch="release/v0.74.0",
                    head_repository={"full_name": repo}, status="completed", conclusion="success")
        jobs = [dict(name=f"test-windows ({leg})", conclusion="success") for leg in FULL_WINDOWS_LEGS]

        def duplicate(event, prior, results=jobs, ref="refs/heads/release/v0.74.0"):
            with tempfile.TemporaryDirectory() as tmp:
                output = Path(tmp) / "output"
                output.touch()
                env = dict(os.environ, GITHUB_REPOSITORY=repo, GITHUB_SHA=sha, GITHUB_OUTPUT=str(output),
                           GITHUB_EVENT_NAME=event, GITHUB_REF=ref, RUNS=json.dumps({"workflow_runs": [prior]}),
                           JOBS=json.dumps({"jobs": results}))
                subprocess.run(["bash", "-c", stub + script], env=env, capture_output=True, check=True)
                return output.read_text() == "duplicate=true\n"

        dispatch = dict(push, event="workflow_dispatch")
        self.assertTrue(duplicate("workflow_dispatch", push))
        self.assertFalse(duplicate("workflow_dispatch", push, ref="refs/heads/main"))
        self.assertTrue(duplicate("push", dispatch))
        self.assertFalse(duplicate("schedule", push))
        self.assertFalse(duplicate("workflow_dispatch", dispatch))
        for i, job in enumerate(jobs):
            with self.subTest(job=job["name"]):
                missing = jobs[:i] + jobs[i + 1:]
                self.assertFalse(duplicate("workflow_dispatch", push, missing))
                self.assertFalse(duplicate("workflow_dispatch", push, [*missing, dict(job, conclusion="skipped")]))
        wrong_name = dict(jobs[-1], name="test-windows (other)")
        self.assertFalse(duplicate("workflow_dispatch", push, [*jobs[:-1], wrong_name]))
        for change in (dict(head_branch="feature/topic"), dict(head_sha="b" * 40), dict(conclusion="failure"),
                       dict(head_repository={"full_name": "other/zams"}), dict(event="schedule")):
            with self.subTest(change=change):
                self.assertFalse(duplicate("workflow_dispatch", dict(push, **change)))

    def matrix_tests(self, workflow, job, legs):
        body = workflow_jobs((WORKFLOWS / workflow).read_text())[job]
        commands = {leg: leg_commands(body, leg) for leg in legs}
        # Catch unguarded cargo commands and tests assigned to a nonexistent leg.
        all_commands = matrix_commands(body)
        self.assertCountEqual(all_commands, [cmd for group in commands.values() for cmd in group])
        if job == "test-windows":
            threads = " --test-threads=4"
            # Fetch, each guarded listing and each single-command shard exit immediately on failure.
            single = sum(len(group) == 1 for group in commands.values())
            self.assertEqual(body.count("if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }"),
                             1 + body.count("--list --format terse") + single)
            for leg, group in commands.items():
                for cmd in group:
                    self.assertIn(" -- ", cmd)
                    self.assertTrue(cmd.endswith(threads), cmd)
                commands[leg] = [cmd.removesuffix(threads).removesuffix(" --") for cmd in group]
        return commands

    def explicit_targets(self, command, package_flags):
        targets = re.findall(r" --test ([\w-]+)", command)
        self.assertTrue(targets, command)
        # Reject additional selectors, filters or a combined --doc invocation.
        self.assertEqual(command, f"{TEST} {package_flags}" + "".join(f" --test {t}" for t in targets))
        return targets

    def assert_split(self, first, second, selector, modules):
        # libtest ORs positive filters. Repeating each as a skip gives the exact complement.
        prefix = f"{TEST} {selector} -- "
        self.assertEqual(first, prefix + " ".join(f"{module}::" for module in modules))
        self.assertEqual(second, prefix + " ".join(f"--skip {module}::" for module in modules))

    def test_curated_windows_covers_native_cli_and_osdi(self):
        commands = self.matrix_tests("public-ci.yml", "test-windows", FAST_WINDOWS_LEGS)
        self.assertEqual(commands["curated"], [
            f"{TEST} -p zams-osdi --lib --tests", f"{TEST} -p zams-cli --lib --bins",
        ])
        cli, = commands["curated-integration"]
        targets = self.explicit_targets(cli, "-p zams-cli")
        self.assertCountEqual(targets, [
            "v020_cross_os_paths", "v014_pdk_install", "v020_pdk_install_doctor",
            "v032_finfet_gan_osdi", "cosim", "workflow", "v0440_sim_windows",
        ])
        self.assertTrue(set(targets) <= auto_targets("zams-cli"))
        osdi_executables = 1 + len(auto_targets("zams-osdi"))
        self.assertLessEqual(osdi_executables + cli_unit_executables(), 12)
        self.assertEqual(commands["static-release-smoke"], [])

    def test_only_windows_static_smoke_relaxes_release_profile(self):
        public = (WORKFLOWS / "public-ci.yml").read_text()
        windows = workflow_jobs(public)["test-windows"]
        smoke = windows.split("if: matrix.leg == 'static-release-smoke'\n")[1].split("\n      - ")[0]
        self.assertIn('RUSTFLAGS: "-C target-feature=+crt-static"', smoke)
        for key, value in (("CARGO_PROFILE_RELEASE_LTO", "off"), ("CARGO_PROFILE_RELEASE_CODEGEN_UNITS", "16")):
            self.assertIn(f'{key}: "{value}"', smoke)
            self.assertEqual(public.count(key), 1)
            for workflow in ("windows-full.yml", "release.yml"):
                self.assertNotIn(key, (WORKFLOWS / workflow).read_text())
        for marker in ("cargo build --release", "zams-bench.exe --verify", "SAR code 101", "ExtractToFile"):
            self.assertIn(marker, smoke)

    def test_windows_solver_compile_modes_and_workspace(self):
        windows = self.matrix_tests("windows-full.yml", "test-windows", FULL_WINDOWS_LEGS)
        first, = windows["solve-lib-a"]
        second, = windows["solve-lib-b"]
        self.assert_split(first, second, "-p zams-solve --lib", ("circuit", "netlist"))
        workspace = f"{TEST} --workspace --exclude zams-solve --exclude zams-cli"
        self.assertEqual(windows["workspace"], [f"{workspace} --lib --tests", f"{workspace} --doc"])
        self.assertEqual(windows["solve-int-b"][1:], [f"{TEST} -p zams-solve --doc"])
        full = (WORKFLOWS / "windows-full.yml").read_text()
        self.assertNotIn("python3", full)
        steps = workflow_jobs(full)["test-windows"].split("\n      - ")
        for leg in ("solve-lib-a", "solve-lib-b"):
            step, = [s for s in steps if f"if: matrix.leg == '{leg}'" in s]
            command, = windows[leg]
            listing = command.replace(" -- ", " -- --list --format terse ")
            self.assertEqual(cargo_test_commands(step), [listing, command + " --test-threads=4"])
            self.assertIn(f"$tests = {listing}\n          if ($LASTEXITCODE -ne 0) {{ exit $LASTEXITCODE }}", step)
            self.assertIn("$count = @($tests | Where-Object { $_ -match ': test$' }).Count", step)
            self.assertLess(step.index("if ($count -lt 100) { throw"), step.index(command + " --test-threads=4"))
        for leg in ("solve-int-b", "workspace"):
            step, = [s for s in steps if f"if: matrix.leg == '{leg}'" in s]
            self.assertIn("shell: pwsh", step)
            script = re.sub(r" `\n\s*", " ", step.split("run: |\n")[1])
            lines = textwrap.dedent(script).strip().splitlines()
            self.assertEqual(lines[:2], ["$PSNativeCommandUseErrorActionPreference = $false", "$rc = 0"])
            self.assertEqual(lines[2:-1:2], [f"{cmd} -- --test-threads=4" for cmd in windows[leg]])
            self.assertEqual(lines[3:-1:2], ["if ($LASTEXITCODE -ne 0) { $rc = $LASTEXITCODE }"] * 2)
            self.assertEqual(lines[-1], "exit $rc")

    def test_windows_solve_integrations_preserve_original_target_union(self):
        windows = self.matrix_tests("windows-full.yml", "test-windows", FULL_WINDOWS_LEGS)
        a, = windows["solve-int-a"]
        b, _ = windows["solve-int-b"]
        c, = windows["solve-int-c"]
        groups = [self.explicit_targets(cmd, "-p zams-solve") for cmd in (a, b, c)]
        self.assertIn("suite_l1_core", groups[0])
        self.assertIn("suite_l3_speed", groups[1])
        self.assertIn("suite_l4_solver_core", groups[1])
        self.assertLessEqual(max(map(len, groups)), 20)
        selected = [t for group in groups for t in group]
        self.assertCountEqual(selected, auto_targets("zams-solve"))
        # Expand the original two metadata-driven shards. Count occurrences so
        # a repeated target or a future unassigned Cargo target fails CI.
        original = windows_full_shards.shards()
        self.assertCountEqual(selected, [t for group in original.values() for t in group])

    def test_cli_legs_cover_every_target_once(self):
        linux = self.matrix_tests("public-ci.yml", "test", LINUX_LEGS)
        windows = self.matrix_tests("windows-full.yml", "test-windows", FULL_WINDOWS_LEGS)
        self.assertEqual(len(windows["cli-1"]), 1)
        self.assertEqual(len(windows["cli-5"]), 2)
        self.assertCountEqual(self.explicit_targets(windows["cli-5"][1], "-p zams-cli"), [
            "suite_l10_dogfood", "v0490_hardening_b", "suite_l7_v012", "bjt_osdi_adjoint_cli", "v0440_shared_tape_mc",
            "v0440_rom_export", "determinism_cert_cli", "ac_recycling", "saltation_swcap_cli",
        ])
        for platform, shards in (("linux", linux), ("windows", windows)):
            self.assert_split(shards["cli-1"][0], shards["cli-2"][0], "-p zams-cli --test suite_l5_core",
                              ("front", "m45_info_captab", "m46_study", "m47_crystal_resonator"))
            # The two complementary commands above account for one complete integration target.
            selected = ["suite_l5_core"]
            for leg in CLI_LEGS:
                with self.subTest(platform=platform, leg=leg):
                    commands = shards[leg]
                    self.assertTrue(commands)
                    flags = "-p zams-cli"
                    if leg == "cli-0":
                        command, docs = commands
                        self.assertEqual(docs, f"{TEST} -p zams-cli --doc")
                        commands = [command]
                        flags += " --lib --bins" if platform == "windows" else " --bins"
                    elif leg in ("cli-1", "cli-2"):
                        commands = commands[1:]  # Already checked the filtered harness above.
                    for command in commands:
                        targets = self.explicit_targets(command, flags)
                        selected.extend(targets)
                        harnesses = cli_unit_executables() if leg == "cli-0" else 0
                        self.assertLessEqual(harnesses + len(targets), 18)
            self.assertCountEqual(selected, auto_targets("zams-cli"))

    def test_linux_solver_and_remaining_workspace_cover_every_target_once(self):
        linux = self.matrix_tests("public-ci.yml", "test", LINUX_LEGS)
        first, = linux["solve-a"]
        second, docs = linux["solve-b"]
        self.assert_split(first, second, "-p zams-solve --lib", ("circuit", "netlist"))
        self.assertEqual(docs, f"{TEST} -p zams-solve --doc")
        speed, = linux["solve-c"]
        core, others, other_docs = linux["solve-d"]
        left = self.explicit_targets(speed, "-p zams-solve")
        right = self.explicit_targets(core, "-p zams-solve")
        self.assertIn("suite_l3_speed", left)
        self.assertIn("suite_l1_core", right)
        self.assertCountEqual(left + right, auto_targets("zams-solve"))
        self.assertLessEqual(abs(len(left) - len(right)), 1)
        self.assertLessEqual(len(left), 24)
        self.assertLessEqual(len(right), 24)
        workspace = f"{TEST} --workspace --exclude zams-solve --exclude zams-cli"
        self.assertEqual(others, f"{workspace} --lib --tests")
        self.assertEqual(other_docs, f"{workspace} --doc")

    def test_macos_runs_hb_and_native_bsim4(self):
        jobs = workflow_jobs((WORKFLOWS / "public-ci.yml").read_text())
        mac = jobs["test-macos"]
        self.assertNotIn("\n\n", mac.strip())
        self.assertIn("runs-on: macos-15", mac)
        self.assertIn("leg: [int, lib]", mac)
        commands = self.matrix_tests("public-ci.yml", "test-macos", ("int", "lib"))
        self.assertEqual(commands["lib"], [f"{TEST} -p zams-detmath", f"{TEST} -p zams-cli --lib"])
        cli, solve = commands["int"]
        self.assertCountEqual(self.explicit_targets(cli, "-p zams-cli"), [
            "v020_cross_os_paths", "v020_pdk_install_doctor", "v014_pdk_install", "v032_finfet_gan_osdi",
            "v0440_rom_export", "v0440_sim_windows", "v0460_cli_native_bsim4",
        ])
        self.assertCountEqual(self.explicit_targets(solve, "-p zams-solve"), [
            "v0460_hb_turbo", "v0460_native_bsim4_soa", "v0470_pss_turbo",
        ])
        self.assertIn("brew install icarus-verilog", mac.split("if: matrix.leg")[0])
        binary, = [step for step in mac.split("\n      - ") if "cargo build" in step]
        self.assertIn("if: matrix.leg == 'int'", binary)
        self.assertLess(mac.index("--test v0470_pss_turbo"),
                        mac.index("cargo build --offline --locked -p zams-cli --bin zams"))
        self.assertIn("shasum -a 256", binary)
        self.assertIn("scripts/archive_smoke.py --zams target/debug/zams", binary)

    def test_archive_smoke_expects_the_current_result_schema(self):
        smoke = (SCRIPTS / "archive_smoke.py").read_text()
        cli = (SCRIPTS.parent / "crates/zams-cli/src/sim/summary.rs").read_text()
        schema = re.search(r"zams\.result/\d+", cli)[0]
        self.assertEqual(re.findall(r"zams\.result/\d+", smoke), [schema])


class ReleasePromotion(unittest.TestCase):
    """Run the promotion CLI with real Git refs and archives. Only the REST transport is stubbed."""

    tag = "v0.75.0"
    workflow = ".github/workflows/release.yml"
    shared = ("linux-x86_64", "linux-aarch64", "windows-x86_64")
    legal = ("LICENSE", "crates/zams-detmath/LICENSE-libm.txt", "THIRD_PARTY_NOTICES.md",
             *sorted("LICENSES/" + p.name for p in (SCRIPTS.parent / "LICENSES").glob("*.txt")))

    def git(self, *args):
        return subprocess.check_output(["git", *args], cwd=self.root, env=self.env,
                                       text=True, stderr=subprocess.PIPE).strip()

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name) / "checkout"
        self.root.mkdir()
        self.remote = str(Path(tmp.name) / "origin.git")
        self.env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
        self.git("init", "-q")
        self.git("config", "user.name", "ds54e")
        self.git("config", "user.email", "17592097+ds54e@users.noreply.github.com")
        self.git("config", "commit.gpgsign", "false")
        self.git("commit", "--allow-empty", "-qm", "Previous version")
        self.old = self.git("rev-parse", "HEAD")
        for path in self.legal + ("tools/zams-cosim-celox/Cargo.lock",
                                  "tools/zams-cosim-xezim/PIN.json"):
            (self.root / path).parent.mkdir(parents=True, exist_ok=True)
            (self.root / path).write_bytes(b"fixture")
        self.xezim_pin = json.dumps({"version": "9.8.7"}).encode()
        (self.root / "tools/zams-cosim-xezim/PIN.json").write_bytes(self.xezim_pin)
        (self.root / self.workflow).parent.mkdir(parents=True)
        shutil.copy(WORKFLOWS / "release.yml", self.root / self.workflow)
        (self.root / "VERSION").write_bytes(b"0.75.0")
        (self.root / "scripts").mkdir()
        for script in ("verify_release_promotion.py", "cosim_release.py", "sign_osdi_manifest.sh"):
            shutil.copy(SCRIPTS / script, self.root / "scripts")
        self.git("add", ".")
        self.git("commit", "-qm", "Release candidate")
        self.sha = self.git("rev-parse", "HEAD")
        self.tree = self.git("rev-parse", "HEAD^{tree}")
        self.git("tag", "-a", self.tag, "-m", "Release")
        self.git("clone", "--bare", ".", self.remote)
        self.git("remote", "add", "origin", self.remote)
        self.git("tag", "-d", self.tag)  # Only the remote has the annotated tag.
        self.env.update(GITHUB_REPOSITORY="ds54e/zams", GITHUB_SHA=self.sha, WORKFLOW_SHA=self.sha,
                        RELEASE_TAG=self.tag, PROMOTE_DRY_RUN_ID="42", GH_TOKEN="fixture",
                        GITHUB_EVENT_NAME="workflow_dispatch", TMPDIR=tmp.name)
        self.run_info = dict(id=42, run_attempt=2, path=self.workflow, head_sha=self.sha,
                             head_repository={"full_name": "ds54e/zams"}, event="workflow_dispatch",
                             status="completed", conclusion="success")
        self.blob = {"sha": self.git("rev-parse", "HEAD:" + self.workflow)}
        self.artifacts = []
        self.jobs = []
        self.archive_bytes = {}
        self.add_job("verify")
        self.add_job("promote-fetch", "skipped")
        self.add_job("publish", "skipped")
        for target in (*self.shared, "macos-aarch64"):
            self.build(target)

    def add_job(self, name, conclusion="success"):
        self.jobs.append(dict(name=name, status="completed", conclusion=conclusion, run_attempt=2,
                              started_at="2026-01-02T10:00:00Z", completed_at="2026-01-02T10:10:00Z"))

    @staticmethod
    def archive(files, zip_format):
        out = io.BytesIO()
        if zip_format:
            with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
                for name, data in files.items():
                    z.writestr(name, data)
        else:
            with tarfile.open(fileobj=out, mode="w:gz") as tar:
                for name, data in files.items():
                    member = tarfile.TarInfo(name)
                    member.mode = 0o644 if name == "xezim-LICENSE" else 0o755
                    member.size = len(data)
                    tar.addfile(member, io.BytesIO(data))
        return out.getvalue()

    def upload(self, name, files):
        number = len(self.artifacts) + 1
        data = self.archive(files, True)
        (self.root / f"{number}.zip").write_bytes(data)
        self.artifacts.append(dict(id=number, name=name, digest="sha256:" + hashlib.sha256(data).hexdigest(),
                                   expired=False, created_at="2026-01-02T10:05:00Z",
                                   workflow_run={"id": 42, "head_sha": self.sha}))

    def bundle(self, name, asset, files, **metadata):
        data = self.archive(files, asset.endswith(".zip"))
        digest = hashlib.sha256(data).hexdigest()
        outer = {asset: data, asset + ".sha256": f"{digest}  {asset}\n".encode()}
        if metadata:
            pin = "pin_sha256" if metadata["package"] == "cosim-xezim" else "cargo_lock_sha256"
            metadata.update({"github.sha": self.sha, "source_tree": self.tree, "archive_sha256": digest,
                             pin: hashlib.sha256(self.xezim_pin if pin == "pin_sha256" else b"fixture").hexdigest()})
            outer["provenance.json"] = json.dumps(metadata).encode()
        self.upload(name, outer)
        return data

    def build(self, target):
        linux = target.startswith("linux-")
        exe = ".exe" if target.startswith("windows-") else ""
        suffix = target + (".zip" if exe else ".tar.gz")
        legal = dict.fromkeys(self.legal, b"fixture")
        cli = b'#!/bin/sh\ncase "$1" in --version) echo zams 0.75.0;; demo) exit 0;; pdk) echo resistor_2;; esac\n'
        self.add_job(f"build (cli, {target})")
        self.archive_bytes[f"zams-{self.tag}-{suffix}"] = self.bundle(
            f"release-cli-{target}", f"zams-{self.tag}-rc.0-{suffix}", {**legal, "zams" + exe: cli})
        name = f"cross-os-digest-{target}"
        self.upload(name, {name + ".txt": ("a" * 64 + "  " + target + "\n").encode()})
        if linux:
            self.upload("smoke-osdi-" + target.split("-")[1], {"resistor.osdi": b"resistor"})
        if target not in self.shared:
            return

        host = target.split("-")[1] + ("-unknown-linux-gnu" if linux else "-pc-windows-msvc")
        runners = legal.copy()
        package = "cosim-celox"
        self.add_job(f"build ({package}, {target})")
        binary = "celox-cosim" + exe
        runner = b'''#!/bin/sh
case "$1" in
  --protocol) echo ZAMS_COSIM_RUNNER_V4 ;;
  -s) echo "ZAMS_COSIM_RUNNER_V4 07 1000 0 clk:I:L:1:0000000000000000 rst:I:L:1:0000000000000000 count:O:L:16:0000000000000000"
      cat ;;
  --standalone|--engine) cat ;;
esac
'''
        inputs = {binary: runner}
        runners["zams-" + binary] = inputs[binary]
        self.bundle(f"intermediate-{package}-{target}", f"{package}-{target}.tar.gz", inputs,
                    package=package, target=target, rustc=f"host: {host}\nrelease: 1.100.1\n")
        if linux:
            self.add_job(f"build (cosim-xezim, {target})")
            xezim = b"""#!/bin/sh
case "$*" in
  -V) echo xezim version 9.8.7 ;;
  "--no-cache -s zams_rtl_probe "*) test -s "$4" && echo 'zams-rtl fc 08 04 f0' ;;
  "-s inverter inverter.sv") test -s inverter.sv && printf '0 -> 1\\n1 -> 0\\n' ;;
  *) exit 1 ;;
esac
"""
            runners.update({"zams-xezim": xezim, "LICENSES/xezim/LICENSE": b"L", "xezim-cache-key": b"key\n"})
            self.bundle(f"intermediate-cosim-xezim-{target}", f"cosim-xezim-{target}.tar.gz",
                        {"zams-xezim": xezim, "xezim-LICENSE": b"L"}, package="cosim-xezim", target=target,
                        rustc=f"host: {host}\nrelease: 1.100.0\n")
        self.add_job(f"package-cosim-runners ({target})")
        self.archive_bytes[f"zams-cosim-runners-{self.tag}-{suffix}"] = self.bundle(
            f"release-cosim-runners-{target}", f"zams-cosim-runners-{self.tag}-rc.0-{suffix}", runners)

    def promote(self, error=None, **env):
        responses = {
            "actions/runs/42": self.run_info,
            f"contents/{self.workflow}?ref={self.sha}": self.blob,
            "actions/runs/42/attempts/2/jobs?per_page=100": {"total_count": len(self.jobs), "jobs": self.jobs},
            "actions/runs/42/artifacts?per_page=100": {"total_count": len(self.artifacts), "artifacts": self.artifacts},
        }
        (self.root / "api.json").write_text(json.dumps(responses))
        transport = """
import io, json, re, runpy, urllib.request
from pathlib import Path
responses = json.loads(Path("api.json").read_text())
def offline(request, timeout):
    assert request.unredirected_hdrs["Authorization"] == "Bearer fixture"
    endpoint = request.full_url.split("https://api.github.com/repos/ds54e/zams/")[1]
    download = re.fullmatch("actions/artifacts/([0-9]+)/zip", endpoint)
    if download:
        return open(download[1] + ".zip", "rb")
    return io.BytesIO(json.dumps(responses[endpoint]).encode())
urllib.request.urlopen = offline
runpy.run_path("scripts/verify_release_promotion.py", run_name="__main__")
"""
        result = subprocess.run([sys.executable, "-c", transport], cwd=self.root, env={**self.env, **env},
                                capture_output=True, text=True)
        if error is None:
            self.assertEqual(result.returncode, 0, result.stderr)
            return self.root / "promoted"
        self.assertNotEqual(result.returncode, 0, result.stderr)
        self.assertIn(error, result.stderr)
        self.assertFalse((self.root / "promoted").exists())

    def test_promotes_exact_inventory_and_preserves_all_seven_archives(self):
        outputs = self.promote()
        jobs = workflow_jobs((WORKFLOWS / "release.yml").read_text())
        mirrored = re.findall(r"with: {name: ([\w-]+), path: promoted/\1/, if-no-files-found: error}",
                              jobs["promote-fetch"])
        self.assertEqual(len(mirrored), 18)
        self.assertCountEqual([p.name for p in outputs.iterdir()], mirrored)
        self.assertEqual(len(self.archive_bytes), 7)
        for asset, data in self.archive_bytes.items():
            path, = outputs.glob(f"release-*/{asset}")
            self.assertEqual(path.read_bytes(), data)
            self.assertEqual(path.with_name(asset + ".sha256").read_text(),
                             f"{hashlib.sha256(data).hexdigest()}  {asset}\n")
        self.assertFalse(list(outputs.rglob("*-rc.0-*")))

    def workflow_step(self, job, name, cwd, stub="", error=None, **env):
        body = workflow_jobs((WORKFLOWS / "release.yml").read_text())[job]
        step, = [s for s in body.split("\n      - ") if name in s]
        script = textwrap.dedent(step.split("run: |\n")[1])
        result = subprocess.run(["bash", "-ec", stub + "\n" + script], cwd=cwd,
                                env={**self.env, **env}, capture_output=True, text=True)
        if error is None:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(error, result.stderr)

    @unittest.skipUnless(shutil.which("bash") and shutil.which("sha256sum"), "requires Bash and sha256sum")
    def test_promote_through_smoke_package_verify_and_draft(self):
        for ref in ("refs/heads/release/", "refs/tags/"):
            self.git("--git-dir", self.remote, "update-ref", ref + self.tag, self.sha)
        outputs = self.promote()
        dist = self.root / "dist"
        dist.mkdir()
        for path in outputs.glob("release-cli-*/*"):
            shutil.copy(path, dist)

        for path in outputs.glob("cross-os-digest-*"):
            shutil.copytree(path, self.root / "digests" / path.name)
        self.workflow_step("verify", "Compare all four cross-OS digests", self.root)

        # Execute the workflow's shell with fixture binaries and a local stand-in for Docker.
        for arch in ("x86_64", "aarch64"):
            smoke = outputs / f"release-cli-linux-{arch}"
            shutil.copy(outputs / f"smoke-osdi-{arch}/resistor.osdi", smoke)
            self.workflow_step("linux-smoke", "Test the archived CLI", smoke, ARCH=arch, IMAGE="offline",
                               stub='docker() { test -s resistor.osdi && bash -ec "${!#}"; }')

        # Use the actual runner provenance checks, packaging and sidecar generation.
        for target in self.shared:
            work = self.root / target
            work.mkdir()
            backends = ("celox", "xezim") if target.startswith("linux-") else ("celox",)
            for backend in backends:
                package = "cosim-" + backend
                shutil.copytree(outputs / f"intermediate-{package}-{target}", work / "intermediate" / package)
            for path in ("LICENSE", "THIRD_PARTY_NOTICES.md"):
                shutil.copy(self.root / path, work)
            for path in ("scripts", "tools", "LICENSES", "crates"):
                shutil.copytree(self.root / path, work / path)
            key = work / "tools/zams-cosim-xezim/cache.sh"
            shutil.copy(SCRIPTS.parent / "tools/zams-cosim-xezim/check-rtl.sh", key.parent)
            probe = Path("crates/zams-cli/src/digital/xezim_probe.sv")
            (work / probe).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(SCRIPTS.parent / probe, work / probe)
            key.write_text("#!/bin/sh\necho key\n")
            key.chmod(0o755)
            system, arch = target.split("-")
            env = dict(TARGET_OS=system, ARCH=arch, PYTHON=sys.executable, SOURCE_SHA=self.sha)
            self.workflow_step("package-cosim-runners", "Verify runner checksums", work, **env)
            # On POSIX, the Windows ZIP extractor needs to restore executable bits for the stubs.
            shim = r'''
            python() {
              python3 "$@"
              if [[ "$3" == -e ]]; then chmod +x unpacked/*.exe; fi
            }
            '''
            # Exercise cold packaging, then replace its output with the downloaded dry-run bytes.
            step = "Package and test the archived companion"
            self.workflow_step("package-cosim-runners", step, work, stub=shim, PROMOTE_DRY_RUN_ID="",
                               RELEASE_TAG=self.tag + "-rc.0", **env)
            checksum = workflow_jobs((WORKFLOWS / "release.yml").read_text())["build"]
            script = textwrap.dedent(checksum.split("run: &checksum-archive |\n")[1].split("\n      - ")[0])
            subprocess.run(["bash", "-ec", script], cwd=work, env={**self.env, **env}, check=True)
            (work / "dist").rename(work / "cold")
            (work / "unpacked").rename(work / "cold-unpacked")
            (work / "bundle").rename(work / "cold-bundle")
            shutil.copytree(outputs / f"release-cosim-runners-{target}", work / "dist")
            self.workflow_step("package-cosim-runners", step, work, stub=shim, **env)
            for path in (work / "dist").iterdir():
                shutil.copy(path, dist)

        for asset, data in self.archive_bytes.items():
            self.assertEqual((dist / asset).read_bytes(), data)
        self.workflow_step("verify", "Verify the seven archives", dist)
        self.assertEqual(len((dist / "SHA256SUMS").read_text().splitlines()), 7)
        self.draft(8)
        if shutil.which("gpg") and shutil.which("gpgv"):
            home = self.root / "keys"
            home.mkdir(mode=0o700)

            def gpg(*args):
                return subprocess.check_output(["gpg", "--homedir", home, "--batch", *args],
                                               stderr=subprocess.PIPE, text=True)

            gpg("--pinentry-mode", "loopback", "--passphrase", "", "--quick-generate-key",
                "Release test <release@example.invalid>", "ed25519", "sign", "1d")
            pin = next(line.split(":")[9] for line in gpg("--with-colons", "--list-keys").splitlines()
                       if line.startswith("fpr:"))
            (home / "zams-release.asc").write_text(gpg("--armor", "--export", pin))
            self.workflow_step("publish", "Sign checksums", dist, RELEASE_SIGNED="true",
                               RELEASE_GPG_FINGERPRINT=pin, RELEASE_GPG_PRIVATE_KEY=gpg("--armor", "--export-secret-keys"),
                               RELEASE_GPG_PASSPHRASE="", OSDI_GPG_PRIVATE_KEY="", OSDI_GPG_PASSPHRASE="")
            gpg("--verify", dist / "SHA256SUMS.asc", dist / "SHA256SUMS")
            self.draft(9)
        self.draft(None)  # Simulate the release branch moving during the upload.

    def draft(self, count):
        stub = r'''
        gh() {
          [[ "$1" == release && "$3" == v0.75.0 ]]
          case "$2" in
            create) mkdir draft; for a in "${@:4}"; do
                      if [[ "$a" == dist/* ]]; then cp "$a" draft/; fi
                    done ;;
            download)
              cp draft/* "$5/"
              if [[ -n "$MOVE_TO" ]]; then
                git --git-dir ../origin.git update-ref "refs/heads/release/$3" "$MOVE_TO"
              fi ;;
            edit) test "$4" = --draft=false && mv draft published ;;
            *) return 1 ;;
          esac
        }
        '''
        published = self.root / "published"
        if count is None:
            self.workflow_step("publish", "Verify uploaded draft", self.root, stub=stub,
                               MOVE_TO=self.old, error="and tag differ")
            self.assertFalse(published.exists())
            return
        self.workflow_step("publish", "Verify uploaded draft", self.root, stub=stub, MOVE_TO="")
        self.assertEqual(len(list(published.iterdir())), count)
        self.assertEqual((published / "SHA256SUMS.asc").exists(), count == 9)
        shutil.rmtree(published)

    def test_strict_tag_version_and_remote_ref_parity(self):
        for tag in ("", "v0.74.0", "v0.75.0-rc.0", "v0.75.0\n", "v0.75.0^{commit}"):
            with self.subTest(tag=tag):
                self.promote("VERSION", RELEASE_TAG=tag)
        for version in (b"0.75.0\n", b"01.2.3", b"10.075.0"):
            with self.subTest(version=version):
                (self.root / "VERSION").write_bytes(version)
                self.promote("VERSION", RELEASE_TAG="v" + version.decode().strip())
        (self.root / "VERSION").write_bytes(b"0.75.0")
        self.promote("dispatched commit", GITHUB_SHA=self.old)
        self.promote("numeric dry-run ID", PROMOTE_DRY_RUN_ID="42/../17")
        remote = ("--git-dir", self.remote, "update-ref")
        branch = "refs/heads/release/" + self.tag
        tag = "refs/tags/" + self.tag
        self.git(*remote, branch, self.old)
        self.promote("and tag differ")
        self.git(*remote, "-d", branch)
        self.git(*remote, "-d", tag)
        self.promote("missing remote tag")  # An existing local tag is insufficient.
        self.git("tag", "-d", self.tag)
        self.git(*remote, tag, self.old)
        self.promote("dispatched commit")

    def test_rejects_untrusted_runs_and_modified_workflow_blob(self):
        for key, value in (("id", 99), ("head_sha", self.old), ("path", ".github/workflows/public-ci.yml"),
                           ("event", "push"), ("status", "in_progress"), ("conclusion", "failure"),
                           ("conclusion", "cancelled"), ("head_repository", {"full_name": "fork/zams"}),
                           ("run_attempt", 0)):
            with self.subTest(key=key, value=value), mock.patch.dict(self.run_info, {key: value}):
                self.promote("successful completed release dry run")
        with mock.patch.dict(self.blob, sha="0" * 40):
            self.promote("workflow blob mismatch")
        (self.root / self.workflow).write_text("changed")
        self.promote("workflow blob mismatch")

    def test_requires_the_cold_build_matrix_in_one_attempt(self):
        with mock.patch.dict(self.jobs[-1], run_attempt=1):
            self.promote("dry-run attempt 2")
        for job in self.jobs:
            name = job["name"]
            result = "success" if job["conclusion"] == "skipped" else "skipped"
            with self.subTest(job=name), mock.patch.dict(job, conclusion=result):
                self.promote(f"expected {name}")
        with mock.patch.dict(self.artifacts[0], created_at="2026-01-01T10:05:00Z"):
            self.promote("untrusted artifact")

    def test_rejects_expired_missing_unexpected_and_ambiguous_artifacts(self):
        first = self.artifacts[0]
        for field, value in (("expired", True), ("expired", None), ("id", 2),
                             ("workflow_run", {"id": 43, "head_sha": self.sha})):
            with self.subTest(field=field), mock.patch.dict(first, {field: value}):
                self.promote("untrusted artifact")
        self.artifacts.append(first.copy())
        self.promote("duplicate artifacts")
        self.artifacts.pop()
        self.upload("extra", {"unexpected": b"!"})
        self.promote("unexpected or missing artifacts")
        self.artifacts.pop()
        for item in self.artifacts.copy():
            with self.subTest(missing=item["name"]):
                self.artifacts.remove(item)
                self.promote("unexpected or missing artifacts")
                self.artifacts.append(item)

    def test_all_api_digests_must_match_before_opening_any_zip(self):
        first = self.artifacts[0]
        for digest in (None, "", first["digest"][7:], "sha256:" + "0" * 64):
            with self.subTest(digest=digest), mock.patch.dict(first, digest=digest):
                self.promote("artifact digest mismatch")
        last = self.artifacts[-1]
        with (self.root / f"{last['id']}.zip").open("ab") as stream:
            stream.write(b"tampered")
        self.promote("artifact digest mismatch: " + last["name"])
        # A corrupt initial ZIP with a matching digest must not mask a later digest failure.
        (self.root / "1.zip").write_bytes(b"bad zip")
        first["digest"] = "sha256:" + hashlib.sha256(b"bad zip").hexdigest()
        self.promote("artifact digest mismatch: " + last["name"])

    def test_rejects_unexpected_members_even_with_valid_api_digests(self):
        first = self.artifacts[0]
        path = self.root / "1.zip"
        with zipfile.ZipFile(path) as outer:
            files = {name: outer.read(name) for name in outer.namelist()}
        asset, checksum = files

        def reject(entries, error="unexpected archive member"):
            outer = self.archive(entries, True)
            path.write_bytes(outer)
            first["digest"] = "sha256:" + hashlib.sha256(outer).hexdigest()
            self.promote(error)

        for extra in ("../escape", ".hidden", "dist/extra", "unwanted.exe"):
            with self.subTest(extra=extra):
                reject({**files, extra: b"bad"})
        link = zipfile.ZipInfo(asset)
        link.external_attr = 0o120777 << 16
        reject({link: b"../escape", checksum: files[checksum]})
        reject({asset: files[asset]}, "missing archive members")
        reject({**files, checksum: b"forged"}, "checksum mismatch")
        data = self.archive(dict.fromkeys((*self.legal, "zams", "extra"), b"bad"), False)
        sidecar = hashlib.sha256(data).hexdigest() + "  " + asset + "\n"
        reject({asset: data, checksum: sidecar.encode()})


class CosimRelease(unittest.TestCase):
    """Run the same pack and unpack commands as separate build and packaging jobs."""

    @contextlib.contextmanager
    def artifacts(self, target):
        # Descend from the checkout so git resolves the same tree in all build directories.
        with tempfile.TemporaryDirectory(dir=SCRIPTS.parent) as tmp:
            root = Path(tmp)
            sha = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
            host = {"linux-x86_64": "x86_64-unknown-linux-gnu", "linux-aarch64": "aarch64-unknown-linux-gnu",
                    "windows-x86_64": "x86_64-pc-windows-msvc"}[target]
            command = [sys.executable, SCRIPTS / "cosim_release.py"]
            (root / "intermediate").mkdir()
            versions = {"celox": "1.100.1"}
            if target.startswith("linux-"):
                versions["xezim"] = "1.100.0"
            for backend, version in versions.items():
                package = "cosim-" + backend
                build = root / package
                tool = Path("tools") / ("zams-" + package)
                pin = "PIN.json" if backend == "xezim" else "Cargo.lock"
                for checkout in (root, build):
                    (checkout / tool).mkdir(parents=True)
                    (checkout / tool / pin).write_bytes(package.encode())
                if backend == "xezim":
                    (build / "target/release").mkdir(parents=True)
                    for name in ("zams-xezim", "xezim-LICENSE"):
                        (build / "target/release" / name).write_bytes(name.encode())
                else:
                    (build / tool / "target/release").mkdir(parents=True)
                    binary = backend + "-cosim" + (".exe" if target.startswith("windows") else "")
                    (build / tool / "target/release" / binary).write_bytes(binary.encode())
                rustc = f"rustc {version}\nhost: {host}\nrelease: {version}\n"
                (build / "rustc-version.txt").write_text(rustc)
                subprocess.run([*command, "pack", package, target, sha], cwd=build, check=True)
                download = root / "intermediate" / package
                (build / "intermediate").rename(download)
                archive = download / f"{package}-{target}.tar.gz"
                digest = hashlib.sha256(archive.read_bytes()).hexdigest()
                self.assertEqual((download / f"{archive.name}.sha256").read_bytes(),
                                 f"{digest}  {archive.name}\n".encode())
                record = json.loads((download / "provenance.json").read_text())
                self.assertEqual(record["github.sha"], sha)
                self.assertEqual(record["rustc"], rustc)
                field = "pin_sha256" if backend == "xezim" else "cargo_lock_sha256"
                self.assertEqual(record[field], hashlib.sha256(package.encode()).hexdigest())
            yield root, [*command, "unpack", target, sha]

    def test_intermediate_round_trip_preserves_executables(self):
        for target in ("linux-x86_64", "linux-aarch64", "windows-x86_64"):
            with self.subTest(target=target), self.artifacts(target) as (root, command):
                subprocess.run(command, cwd=root, check=True)
                suffix = ".exe" if target.startswith("windows") else ""
                expected = ["celox-cosim" + suffix]
                if target.startswith("linux"):
                    expected += ["zams-xezim", "xezim-LICENSE"]
                files = list((root / "runners").iterdir())
                self.assertCountEqual([p.name for p in files], expected)
                for path in files:
                    self.assertEqual(path.read_bytes(), path.name.encode())
                    if os.name != "nt":
                        self.assertEqual(os.access(path, os.X_OK), path.name != "xezim-LICENSE")

    def test_xezim_intermediate_is_required_only_on_linux(self):
        for target in ("linux-x86_64", "linux-aarch64", "windows-x86_64"):
            with self.subTest(target=target), self.artifacts(target) as (root, command):
                xezim = root / "intermediate/cosim-xezim"
                if target.startswith("linux-"):
                    xezim.rename(root / "missing")
                else:
                    xezim.mkdir()
                result = subprocess.run(command, cwd=root, capture_output=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(b"unexpected or missing intermediates", result.stderr)
                self.assertFalse((root / "runners").exists())

    def test_linux_rejects_a_validly_sealed_xezim_archive_without_the_binary(self):
        with self.artifacts("linux-x86_64") as (root, command):
            directory = root / "intermediate/cosim-xezim"
            archive = directory / "cosim-xezim-linux-x86_64.tar.gz"
            with tarfile.open(archive, "w:gz") as tar:
                tar.addfile(tarfile.TarInfo("xezim-LICENSE"))
            digest = hashlib.sha256(archive.read_bytes()).hexdigest()
            (directory / (archive.name + ".sha256")).write_bytes(f"{digest}  {archive.name}\n".encode())
            metadata = directory / "provenance.json"
            metadata.write_text(json.dumps({**json.loads(metadata.read_text()), "archive_sha256": digest}))
            result = subprocess.run(command, cwd=root, capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(b"unexpected members", result.stderr)
            self.assertFalse((root / "runners/zams-xezim").exists())

    def test_all_intermediates_must_verify_before_extraction(self):
        with self.artifacts("linux-x86_64") as (root, command):
            for package in ("cosim-celox", "cosim-xezim"):
                pin = "PIN.json" if package == "cosim-xezim" else "Cargo.lock"
                download = root / "intermediate" / package
                archive = download / f"{package}-linux-x86_64.tar.gz"
                metadata = download / "provenance.json"
                record = json.loads(metadata.read_text())
                wrong_sha = json.dumps({**record, "github.sha": "0" * 40}).encode()
                wrong_host = json.dumps({**record, "rustc": record["rustc"].replace("linux", "other")}).encode()
                for path, replacement, error in (
                    (archive, b"corrupt", b"checksum mismatch"),
                    (download / f"{archive.name}.sha256", b"", b"checksum mismatch"),
                    (metadata, wrong_sha, b"github.sha mismatch"),
                    (metadata, b"{}", b"github.sha mismatch"),
                    (metadata, wrong_host, b"unexpected compiler"),
                    (root / f"tools/zams-{package}/{pin}", b"other inputs", b"provenance mismatch"),
                ):
                    with self.subTest(package=package, path=path.name, error=error):
                        original = path.read_bytes()
                        path.write_bytes(replacement)
                        result = subprocess.run(command, cwd=root, capture_output=True)
                        self.assertNotEqual(result.returncode, 0)
                        self.assertIn(error, result.stderr)
                        self.assertFalse((root / "runners").exists())
                        path.write_bytes(original)


class WindowsFullShards(unittest.TestCase):
    def test_partition_covers_cargo_and_tracked_test_roots(self):
        metadata = json.loads(subprocess.check_output(
            ["cargo", "metadata", "--offline", "--locked", "--no-deps", "--format-version", "1"],
            encoding="utf-8",
        ))
        package, = (p for p in metadata["packages"] if p["name"] == "zams-solve")
        tests = [t for t in package["targets"] if "test" in t["kind"]]
        targets = {t["name"]: Path(t["src_path"]) for t in tests if t.get("test", True)}
        disabled = {t["name"] for t in tests if not t.get("test", True)}
        self.assertIn("mono_solve_a", disabled)

        root = SCRIPTS.parent / "crates/zams-solve/tests"
        files = subprocess.check_output(["git", "ls-files", "-z"], cwd=root, encoding="utf-8")
        tracked = {}
        for path in map(Path, files.rstrip("\0").split("\0")):
            if len(path.parts) == 1 and path.suffix == ".rs":
                tracked[path.stem] = root / path
            elif len(path.parts) == 2 and path.name == "main.rs":
                tracked[path.parent.name] = root / path
        self.assertEqual(targets, tracked)
        self.assertEqual(set(targets), auto_targets("zams-solve"))

        shards = windows_full_shards.shards()
        a, b = shards["solve-int-a"], shards["solve-int-b"]
        self.assertEqual(a, ("suite_l1_core", "suite_l3_speed"))
        self.assertLessEqual(set(a), set(targets))
        self.assertTrue(b)
        self.assertEqual(b, sorted(set(targets) - set(a)))
        self.assertTrue(set(a).isdisjoint(b))
        self.assertTrue(disabled.isdisjoint((*a, *b)))
        self.assertCountEqual((*a, *b), targets.keys())

    def test_partition_rejects_unrunnable_or_unassigned_targets(self):
        a = [dict(name=name, kind=["test"]) for name in windows_full_shards.INT_A]
        b = dict(name="new", kind=["test"])
        package = dict(targets=[*a, b], features={})
        for targets, message in (
            (a, "empty"), ([a[0], b], "missing"),
            ([*a, {**b, "required-features": ["opt-in"]}], "required-features"),
            ([*a, b, dict(name="tool", kind=["bin"], test=True)], "bin"),
            ([*a, b, dict(name="demo", kind=["example"], test=True)], "example"),
        ):
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                windows_full_shards.partition(dict(package, targets=targets), {})
        with self.assertRaisesRegex(ValueError, "harness = false"):
            windows_full_shards.partition(package, {"test": [{"name": "new", "harness": False}]})
        b["required-features"] = ["available"]
        package["features"] = {"default": ["alias"], "alias": ["available"], "available": []}
        self.assertEqual(windows_full_shards.partition(package, {})["solve-int-b"], ["new"])

    def test_list_and_run_preserve_libtest_argv_and_exit_code(self):
        shards = {"solve-int-b": ["a", "b"]}
        with mock.patch.object(windows_full_shards, "shards", return_value=shards), \
                mock.patch.object(subprocess, "run") as run:
            with contextlib.redirect_stdout(io.StringIO()) as output:
                windows_full_shards.main(["list", "solve-int-b"])
            self.assertEqual(output.getvalue().splitlines(), ["a", "b"])
            run.assert_not_called()
            for extra in ([], ["--", "--test-threads=4", "--skip", "a b", "--", "-x"]):
                with self.subTest(extra=extra), self.assertRaises(SystemExit) as result:
                    run.return_value.returncode = 101
                    windows_full_shards.main(["run", "solve-int-b", *extra])
                self.assertEqual(result.exception.code, 101)
                run.assert_called_once_with([*TEST.split(), "-p", "zams-solve", "--test", "a", "--test", "b", *extra])
                run.reset_mock()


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
            for name in ("sta", "opensta", "ngspice", "xezim", "verilator", "iverilog", "python3"):
                (tools / name).write_text("")
            base = {"PATH": str(tools), "XDG_CACHE_HOME": "x", "XDG_RUNTIME_DIR": "keep",
                    "XEZIM_BIN": "x", "ZAMS_OSDI_DIR": "x", "ZAMS_REQUIRE_STA": "1",
                    "RUSTUP_HOME": "explicit"}
            env = ci_mirror.sterile_env(base, "ubuntu", str(scratch), home)
            self.assertEqual(set(os.listdir(env["PATH"])), {"iverilog", "python3"})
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
