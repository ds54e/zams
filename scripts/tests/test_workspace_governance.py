"""Test workspace boundaries and test accounting with real Git snapshots."""

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import textwrap
import unittest

from scripts import cargo_toml
from scripts.check_test_migration_ledger import extract_tests
from scripts.check_workspace_dag import ALLOWED, TARGET, census, verify_head, workspace_graph
from scripts.tests.test_charter_gates import GateTest, ROOT, SCRIPTS


DAG = SCRIPTS / "check_workspace_dag.py"
LEDGER = SCRIPTS / "check_test_migration_ledger.py"
SAFE = "#![forbid(unsafe_code)]\n"
API = "crates/zams-api/src/lib.rs"
TESTS = "crates/zams-api/src/tests.rs"
OTHER = "crates/zams-solve/src/new tests.rs"
CASE = '#[test] fn check() { assert_eq!(text(), "value /* kept */"); }\n'


class LiveWorkspace(unittest.TestCase):
    def test_self_check(self):
        for command in ((DAG,), (LEDGER, "HEAD")):
            with self.subTest(script=command[0].name):
                result = subprocess.run([sys.executable, *command], cwd=ROOT, text=True,
                                        capture_output=True, timeout=90)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_fallback_matches_current_manifests(self):
        for path in [ROOT / "Cargo.toml", ROOT / "Cargo.lock",
                     *ROOT.glob("crates/*/Cargo.toml"), *ROOT.glob("tools/*/Cargo.toml")]:
            with self.subTest(path=path):
                data = cargo_toml.cargo_subset(path.read_text(encoding="utf-8"))
                self.assertEqual(data, cargo_toml.read_toml(path))


class GovernanceWorkflow(GateTest):
    def test_lint_uses_event_base_for_both_checks(self):
        ci = (ROOT / ".github/workflows/public-ci.yml").read_text()
        lint = ci.split("\n  lint:\n", 1)[1].split("\n  check-windows-cross:", 1)[0]
        self.assertRegex(lint, r"actions/checkout@.*\n +with:\n +fetch-depth: 0")
        self.assertIn("PR_BASE: ${{ github.event.pull_request.base.sha }}", lint)
        self.assertIn("PUSH_BEFORE: ${{ github.event.before }}", lint)
        block = lint.split("PUSH_BEFORE: ", 1)[1].split("run: |\n", 1)[1].split("\n      - ", 1)[0]
        script = 'function python3() { echo "$@"; }\n' + textwrap.dedent(block)
        first = self.commit()

        def verify(event, before, expected):
            env = dict(self.env, GITHUB_EVENT_NAME=event, PR_BASE=first, PUSH_BEFORE=before)
            output = subprocess.check_output(["bash", "-c", script], cwd=self.repo, env=env, text=True)
            self.assertEqual(output.splitlines(), [
                f"scripts/check_workspace_dag.py --base {expected}",
                f"scripts/check_test_migration_ledger.py {expected}",
            ])

        verify("workflow_dispatch", "", "HEAD")
        self.git("tag", "v1")
        parent = self.commit("First change")
        self.commit("Second change")
        verify("pull_request", parent, first)
        verify("push", parent, parent)
        verify("workflow_dispatch", parent, "v1")
        unrelated = self.git("commit-tree", "HEAD^{tree}", "-m", "Unrelated")
        for invalid in ("", "0" * 40, "a" * 40, "HEAD", unrelated):
            verify("push", invalid, "v1")


class WorkspaceGraph(GateTest):
    def setUp(self):
        super().setUp()
        self.copy_workspace()
        self.copy("arch/track-locks.toml")
        self.write("Cargo.toml", '[workspace]\nmembers = ["crates/*"]\n')
        for manifest in self.repo.glob("crates/*/Cargo.toml"):
            self.write(manifest.parent / "src/lib.rs", SAFE)
        self.base = self.commit()

    def package(self, name, extra="", source=SAFE):
        self.write(f"crates/{name}/Cargo.toml", f'[package]\nname = "{name}"\n{extra}\n')
        self.write(f"crates/{name}/src/lib.rs", source)
        lock = (self.repo / "Cargo.lock").read_text()
        if f'name = "{name}"' not in lock:
            self.write("Cargo.lock", lock + f'\n[[package]]\nname = "{name}"\nversion = "1.0.0"\n')

    def dag(self, *args, error=None):
        self.check(sys.executable, DAG, *args, error=error)

    def future_workspace(self, base=None):
        # Exercise the broader TARGET boundaries independently of current admission.
        original = Path.cwd()
        try:
            os.chdir(self.repo)
            members, _, _ = workspace_graph()
            totals = census(members, base or self.base, None, False)
            if base is None:
                verify_head(totals)
        finally:
            os.chdir(original)

    def test_solve_requires_pattern_and_pattern_is_a_leaf(self):
        self.dag()
        self.package("zams-pattern", '[dependencies]\nzams-api = { path = "../zams-api" }')
        self.dag(error="forbidden dependency zams-pattern -> zams-api")
        self.package("zams-pattern", '[dependencies]\nzams-solve = { path = "../zams-solve" }')
        self.dag(error="dependency cycle")
        self.package("zams-pattern")
        manifest = self.repo / "crates/zams-solve/Cargo.toml"
        self.write(manifest, manifest.read_text().replace('zams-pattern = { path = "../zams-pattern" }', ''))
        self.dag(error="expected the current workspace graph")

    def test_linear_solver_edges_and_track_lock(self):
        lin = "crates/zams-lin/Cargo.toml"
        solve = "crates/zams-solve/Cargo.toml"
        for path, dep in ((lin, "zams-api"), (lin, "zams-pattern"), (solve, "zams-lin")):
            manifest = (self.repo / path).read_text()
            self.write(path, "\n".join(line for line in manifest.splitlines()
                                       if not line.startswith(dep + " =")))
            self.dag(error="expected the current workspace graph")
            self.write(path, manifest)
        self.package("zams-lin", '[dependencies]\nzams-solve = { path = "../zams-solve" }')
        self.dag(error="dependency cycle")
        self.copy(lin)
        self.package("zams-lin", '[dependencies]\nzams-detmath = { path = "../zams-detmath" }')
        self.dag(error="forbidden dependency zams-lin -> zams-detmath")
        self.copy(lin)
        locks = "arch/track-locks.toml"
        self.write(locks, (self.repo / locks).read_text().replace("zams-lin", "zams-ir"))
        self.dag(error="invalid Rev 3.0 R3.6 track locks")

    def test_linear_split_credits_only_removed_identical_assertions(self):
        manifest = "crates/zams-lin/Cargo.toml"
        src = "crates/zams-solve/src/kernel.rs"
        dest = "crates/zams-lin/src/kernel.rs"
        checks = "debug_assert!(ok); debug_assert_eq!(i, j);"
        (self.repo / manifest).unlink()
        self.write(src, checks)
        base = self.commit()
        self.copy(manifest)
        self.write(src, "")
        self.write(dest, checks)
        self.dag("--base", base)
        self.check(SCRIPTS / "check_invariants.sh", base)
        self.git("add", "-A")
        self.check(SCRIPTS / "check_invariants.sh", base)
        for old, new in ((checks, checks), (checks.replace("ok", "other"), checks),
                         ("", checks.replace("ok", "other")),
                         ("", checks + "debug_assert!(ok);")):
            with self.subTest(old=old, new=new):
                self.write(src, old)
                self.write(dest, new)
                self.dag("--base", base, error=dest + ": added restricted")
                self.check(SCRIPTS / "check_invariants.sh", base, error=dest + " added restricted")
        # A restored working tree must not mask a duplicate in the index.
        self.git("add", "-A")
        self.write(dest, checks)
        self.check(SCRIPTS / "check_invariants.sh", base, error=dest + " added restricted")

    def test_exact_internal_packages_and_edges(self):
        lock = (self.repo / "Cargo.lock").read_text()
        for name in ("zams-api", "zams-lin"):
            self.write("Cargo.lock", lock.replace('name = "zams-pattern"', f'name = "{name}"'))
            self.dag(error="undeclared or duplicate workspace package")
        self.write("Cargo.lock", lock.replace(' "zams-lin",', ' "zams-api",'))
        self.dag(error="expected zams-solve dependencies")

    def test_all_target_and_legacy_edges_can_coexist(self):
        self.assertEqual(len(TARGET), 15)
        for name, edges in ALLOWED.items():
            lines = [f'{dep} = {{ path = "../{dep}" }}' for dep in sorted(edges)]
            self.package(name, "\n".join(["[dependencies]", *lines]))
        self.future_workspace()
        self.dag(error="expected the current workspace graph")

    def test_cycles_include_target_and_aliased_dependencies(self):
        self.package("zams-api", """[target.'cfg(target_os = "linux")'.build-dependencies]
            back = { package = "zams-solve", path = "../zams-solve" }
        """)
        self.dag(error="dependency cycle")

    def test_linear_solver_boundary_all_dependency_kinds(self):
        self.package("zams-ir")
        for table in ("dependencies", "dev-dependencies", "build-dependencies",
                      "target.'cfg(unix)'.dependencies", "target.'cfg(windows)'.dev-dependencies"):
            with self.subTest(table=table):
                self.package("zams-lin", f'[{table}]\nzams-ir = {{ path = "../zams-ir" }}')
                self.dag(error="forbidden dependency zams-lin -> zams-ir")

    def test_inherited_dependency_uses_workspace_path_and_package(self):
        self.write("Cargo.toml", """[workspace]
            members = ["crates/*"]
            [workspace.dependencies]
            alias = { package = "zams-pattern", path = "crates/zams-pattern" }
        """)
        self.package("zams-pattern")
        self.package("zams-lin", "[dependencies]\nalias.workspace = true")
        self.future_workspace()
        self.package("zams-device-ir", "[dependencies.alias]\nworkspace = true")
        self.dag(error="zams-device-ir -> zams-pattern")

    def test_leaves_have_no_consumers(self):
        for name in ("zams-detmath-preload", "zams-cli"):
            self.package(name)
            self.package("zams-dev", f'[dependencies]\n{name} = {{ path = "../{name}" }}')
            self.dag(error=f"forbidden dependency zams-dev -> {name}")

    def test_unapproved_or_unregistered_package(self):
        self.package("zams-extra")
        self.dag(error="unapproved or duplicate workspace package")
        self.write("Cargo.toml", '[workspace]\nmembers = ["crates/zams-api", "crates/zams-solve"]\n')
        self.dag(error="unregistered crates")

    def test_tools_are_independent_but_cannot_feed_the_workspace(self):
        self.write("tools/probe/Cargo.toml",
                   '[package]\nname = "probe"\n[dependencies]\nindependent = "1"')
        self.dag()
        self.package("zams-api", '[dev-dependencies]\nx = { package = "probe", path = "../../tools/probe" }')
        self.dag(error="tools dependency")
        self.package("zams-api", '[dependencies]\nlibloading = { path = "../../tools/probe" }')
        self.dag(error="tools dependency")
        self.package("zams-api")
        self.write("tools/probe/Cargo.toml",
                   '[package]\nname = "probe"\n[build-dependencies]\nzams-cli = "1"')
        self.dag(error="forbidden dependency on zams-cli")

    def test_safe_crate_requires_real_crate_attribute(self):
        for source in ("", "// " + SAFE, f'const S: &str = "{SAFE}";',
                       f"mod nested {{ {SAFE} }}", "#![deny(unsafe_code)]"):
            self.package("zams-pattern", source=source)
            self.dag(error="requires #![forbid(unsafe_code)]")
        self.package("zams-pattern", source="//! crate\n#![allow(dead_code)]\n#![ forbid ( unsafe_code ) ]")
        self.dag()

    def test_unauthorized_or_changed_external_lock_pins(self):
        lock = (self.repo / "Cargo.lock").read_text()
        extra = '\n[[package]]\nname = "extra"\nversion = "1.0"\nsource = "registry+other"\n'
        duplicate = "[[package]]" + lock.split("[[package]]")[1]
        for change in (lock + extra, lock + duplicate,
                       lock.replace("\n\n", "\n", extra.count("\n")) + extra,
                       lock.replace("\n\n", "\n", duplicate.count("\n")) + duplicate,
                       lock.replace("1.0.5", "1.0.6"), lock.replace("registry+", "git+", 1),
                       lock.replace("4e7648", "000000")):
            self.write("Cargo.lock", change)
            self.dag(error="unexpected external pins")

    def test_exact_lock_line_count_and_final_newline(self):
        lock = (self.repo / "Cargo.lock").read_text()
        for change in (lock + "\n", lock.rstrip("\n"), lock + "# trailing text", lock[:-1] + "\r"):
            self.write("Cargo.lock", change)
            self.dag(error="79 lines ending with a newline")

    def test_lock_layout_does_not_change_package_identity(self):
        # Declared additions use the semantic pin budget beyond the current layout.
        self.package("zams-ir")
        lock = (self.repo / "Cargo.lock").read_text()
        for change in (lock + "\n", lock.rstrip("\n"), lock + "# trailing text"):
            self.write("Cargo.lock", change)
            self.dag()

    def test_external_edges_are_package_specific_in_lock_and_manifest(self):
        dep = '[dependencies]\nloader = { package = "libloading", version = "0.8.9" }'
        for name in ("zams-osdi", "zams-osdi-legacy"):
            self.package(name, dep)
        self.future_workspace()
        for name in ("zams-lin", "zams-api", "zams-detmath"):
            self.package(name, dep)
            self.dag(error=f"{name}: unapproved external dependency libloading")
            self.copy(f"crates/{name}/Cargo.toml")
        self.package("zams-osdi", '[dependencies]\ncfg-if = "1.0.5"')
        self.dag(error="unapproved external dependency cfg-if")
        self.package("zams-osdi", dep)
        lock = (self.repo / "Cargo.lock").read_text()
        self.write("Cargo.lock", lock.replace(' "zams-pattern",', ' "libloading",', 1))
        self.dag(error="forbidden dependency zams-lin -> libloading")

    def test_manifest_cannot_add_external_crates_with_unchanged_lock(self):
        for spec in ('x = "1"', 'x = { package = "libloading", git = "file:///unused" }',
                     'libloading = "9.0.0"'):
            self.package("zams-api", "[dependencies]\n" + spec)
            self.dag(error="unapproved external dependency")

    def test_new_restricted_constructs_in_nested_untracked_files(self):
        path = "crates/zams-solve/src/nested/file.rs"
        for code in ('unsafe fn f() {}', 'extern /* comment */ "C" {}',
                     'extern "system" {}', 'extern r#"C-unwind"# fn f() {}', 'extern {}',
                     'std::env::var("ZAMS_THREADS")', 'const ZAMS_NEW: usize = 0;',
                     'format!("ZAMS_GROUP_{name}")', 'r#thread_local! {}',
                     'thread_local ! {}', 'debug_assert_eq /* reason */ !(x, y)',
                     'debug_assert!(ok)', '#[target_feature(enable = "avx")] fn f() {}',
                     '#[cfg_attr(unix, target_feature /* cpu */ (enable = "avx"))] fn f() {}'):
            with self.subTest(code=code):
                self.write(path, code)
                self.dag("--base", self.base, error=path + ": added restricted")

    def test_build_sha_lookup_is_limited_to_one_in_cli_build_script(self):
        build = "crates/zams-cli/build.rs"
        lookup = 'let _ = std::env::var("ZAMS_BUILD_SHA");'
        self.write(build, "fn main() {" + lookup + "}")
        self.dag("--base", self.base)
        base = self.commit()
        for extra in (lookup, lookup.replace("ZAMS_BUILD_SHA", "ZAMS_OTHER")):
            with self.subTest(extra=extra):
                self.write(build, "fn main() {" + lookup + extra + "}")
                self.dag("--base", base, error=build + ": added restricted")
        self.write(build, "fn main() {" + lookup + "}")
        other = "crates/zams-api/build.rs"
        self.write(other, "fn main() {" + lookup + "}")
        self.dag("--base", base, error=other + ": added restricted")

    def test_build_scripts_and_external_module_tree(self):
        build = "crates/zams-api/build.rs"
        self.write(build, "extern crate core; fn main() {}")
        self.dag()
        self.write(build, "extern { fn build(); } fn main() {}")
        self.dag(error=build + ": added restricted")
        self.write(build, "fn main() {}")
        self.write("crates/zams-api/shared/mod.rs", 'include!("impl.inc");')
        outside = "crates/zams-api/shared/impl.inc"
        self.write(outside, 'extern "Rust" {}')
        base = self.commit()
        self.write(API, '#[path = "../shared/mod.rs"] mod external;')
        self.dag("--base", base, error=outside + ": added restricted")
        self.write(API, "")
        self.write(build, "mod shared; fn main() {}")
        self.dag("--base", base, error=outside + ": added restricted")

    def test_comments_strings_and_stable_counts(self):
        code = '''// unsafe
            /* nested /* unsafe */ debug_assert!(false); */
            const S: &str = r###"unsafe extern "C" { thread_local! }"###;
            const B: bool = cfg!(target_feature = "avx");
        '''
        self.write(API, code)
        self.dag("--verify-head")
        self.write(API, 'unsafe fn old() {}')
        base = self.commit()
        self.dag("--verify-head", error="register: added restricted")
        self.write(API, code + 'unsafe fn old() {}')
        self.dag("--base", base)
        self.write(API, 'unsafe fn old() {} unsafe fn new() {}')
        self.dag("--base", base, error="unsafe")

    def test_target_feature_expansion_and_ffi_limits(self):
        code = '#[target_feature(enable = "avx2")] fn f() {}'
        self.write(API, code)
        base = self.commit()
        self.write(API, code.replace("avx2", "avx2,avx512f"))
        self.dag("--base", base, error="target_feature")
        self.write(API, code)
        self.package("zams-osdi-legacy", source='unsafe extern "C" fn api() {}')
        self.future_workspace(base)
        self.package("zams-osdi-legacy", source="debug_assert!(false);")
        with self.assertRaisesRegex(ValueError, "debug_assert"):
            self.future_workspace(base)


class MigrationLedger(GateTest):
    def setUp(self):
        super().setUp()
        self.copy("arch/test-dispositions.toml")
        self.write("Cargo.toml", '[workspace]\nmembers = ["crates/*"]\n')
        for name in ("zams-api", "zams-solve"):
            self.write(f"crates/{name}/Cargo.toml", f'[package]\nname = "{name}"\n')
        self.write(API, CASE)
        self.write("crates/zams-solve/src/lib.rs", '#[path = "new tests.rs"] mod moved;')
        self.write(OTHER, "")
        self.base = self.commit()

    def ledger(self, *args, error=None):
        self.check(sys.executable, LEDGER, self.base, *args, error=error)

    def move(self, case):
        self.write(API, "")
        self.write(OTHER, case)

    def test_deleted_or_renamed(self):
        for code in ("", CASE.replace("check", "renamed"), "// " + CASE):
            self.write(API, code)
            self.ledger(error="check: lost test")

    def test_basename_exclusion_cannot_hide_a_crate_in_the_base(self):
        self.write("Cargo.toml", '[workspace]\nmembers = ["crates/*"]\nexclude = ["zams-api"]\n')
        self.base = self.commit()
        self.write(API, "")
        self.ledger(error="check: lost test")

    def test_gating_module_loses_untouched_tests(self):
        self.write(API, "mod tests;")
        self.write(TESTS, CASE)
        self.base = self.commit()
        self.write(API, "#[cfg(any())] mod tests;")
        self.ledger(error=TESTS + ": check: lost test")

    def test_removing_module_loses_untouched_tests(self):
        self.write(API, "mod tests;")
        self.write(TESTS, CASE)
        self.base = self.commit()
        self.write(API, "")
        self.ledger(error=TESTS + ": check: lost test")

    def test_relocation_to_undeclared_file_fails(self):
        self.write(API, "")
        self.write(TESTS, CASE)
        self.ledger(error="check: lost test")

    def test_path_inline_and_include_inherit_guards(self):
        root = 'mod outer { #[path = "suite/root.rs"] pub(crate) mod cases; }'
        child = "crates/zams-api/src/outer/suite/root.rs"
        self.write(API, root)
        self.write(child, "mod nested;")
        self.write("crates/zams-api/src/outer/suite/nested/mod.rs", 'include!(r#"cases.rs"#);')
        self.write("crates/zams-api/src/outer/suite/nested/cases.rs", CASE)
        self.ledger()
        self.base = self.commit()
        self.write(API, "#[cfg(unix)] " + root)
        self.ledger(error="check: lost test")
        self.write(API, root)
        for macro in ("include", "::core::include"):
            self.write("crates/zams-api/src/outer/suite/nested/mod.rs",
                       f'#[cfg(any())] {macro}!("cases.rs");')
            self.ledger(error="check: lost test")

    def test_shared_module_keeps_each_route_and_its_guards(self):
        self.write(API, "mod tests;")
        self.write(TESTS, CASE)
        main = "crates/zams-api/src/main.rs"
        self.write(main, "#[cfg(unix)] mod tests;")
        self.base = self.commit()
        self.write(API, "#[cfg(unix)] mod tests;")
        self.ledger(error="check: lost test")
        self.write(API, "mod tests;")
        self.write(main, "")
        self.ledger(error="check: lost test")

    def test_conventional_cargo_targets(self):
        self.write(API, "")
        targets = ("src/main.rs", "src/bin/tool.rs", "src/bin/more/main.rs", "tests/integration.rs",
                   "tests/suite/main.rs", "benches/bench.rs", "examples/demo.rs")
        for target in targets:
            with self.subTest(target=target):
                path = "crates/zams-api/" + target
                self.write(path, CASE)
                self.ledger()
                self.write(path, "")

    def test_manifest_only_target_changes(self):
        cargo = "crates/zams-api/Cargo.toml"
        package = '[package]\nname = "zams-api"\n'
        self.write(API, "")
        self.write(TESTS, CASE)
        for target in ("[lib]", "[[test]]", "[[bin]]"):
            self.write(cargo, package + target + '\nname = "suite"\npath = "src/tests.rs"\n')
            self.ledger()
        self.base = self.commit()
        self.write(cargo, package)
        self.ledger(error="check: lost test")

    def test_disabling_autotests_loses_integration_tests(self):
        self.write("crates/zams-api/tests/suite.rs", CASE)
        self.base = self.commit()
        self.write("crates/zams-api/Cargo.toml", '[package]\nname = "zams-api"\nautotests = false\n')
        self.ledger(error="check: lost test")

    def test_adding_should_panic_during_relocation_fails(self):
        self.move("#[should_panic]\n" + CASE)
        self.ledger(error="check: lost test")

    def test_weakening_should_panic_during_relocation_fails(self):
        self.write(API, '#[should_panic(expected = "boom")]\n' + CASE)
        self.base = self.commit()
        self.move("#[should_panic]\n" + CASE)
        self.ledger(error="check: lost test")
        self.move('#[allow(dead_code)] #[doc = "note"] #[should_panic (expected="boom")] ' + CASE)
        self.ledger()

    def test_behavioral_attributes_in_place_and_on_relocation(self):
        for attribute in ("#[should_panic]", "#[custom::timeout(30)]", "#[ignore]"):
            with self.subTest(attribute=attribute):
                self.write(OTHER, "")
                self.write(API, attribute + CASE)
                self.ledger("--no-allow-body-edits", error="check: lost test")
                self.move(attribute + CASE)
                self.ledger(error="check: lost test")

    def test_git_mv_cannot_hide_a_changed_body(self):
        dest = "crates/zams-api/src/moved\nsuite.rs"
        self.write(API, "mod suite;")
        self.write("crates/zams-api/src/suite.rs", CASE)
        self.base = self.commit()
        self.git("mv", "crates/zams-api/src/suite.rs", dest)
        self.write(API, r'#[path = "moved\nsuite.rs"] mod suite;')
        self.ledger()
        self.write(dest, CASE.replace("kept", "altered"))
        self.ledger(error="lost test")

    def test_move_with_formatting_and_nested_comments(self):
        self.move("mod new_place {\n" + CASE.replace("text()", "text /* a /* b */ c */ ( )") + "}")
        self.ledger()
        self.write(OTHER, CASE.replace("value ", "value  "))
        self.ledger(error="lost test")

    def test_in_place_edits_default_and_strict(self):
        self.write(API, CASE.replace("text()", "text2()"))
        self.ledger()
        self.ledger("--allow-body-edits")
        self.ledger("--no-allow-body-edits", error="lost test")
        self.check(sys.executable, LEDGER, "--base", self.base)
        self.move(CASE.replace("text()", "text2()"))
        self.ledger("--allow-body-edits", error="lost test")

    def test_deduplicated_include_allows_only_in_place_body_edits(self):
        main = "crates/zams-api/src/main.rs"
        self.write(main, "mod tests;")
        self.write(API, '#[cfg(feature = "embedded")] include!("main.rs");')
        self.write(TESTS, CASE)
        self.base = self.commit()

        self.write(main, "")
        self.write(API, "mod tests;")
        edited = CASE.replace("text()", "text2()")
        self.write(TESTS, edited)
        self.ledger()
        self.ledger("--no-allow-body-edits", error="check: lost test")
        for attr in ("#[ignore]", "#[cfg(unix)]", "#[should_panic]"):
            with self.subTest(attr=attr):
                self.write(TESTS, attr + edited)
                self.ledger(error="check: lost test")
        self.write(API, "mod moved;")
        for body in (CASE, edited):
            with self.subTest(body=body):
                self.write("crates/zams-api/src/moved.rs", body)
                self.ledger(error="check: lost test")

    def test_unchanged_destination_cannot_cover_a_deletion(self):
        self.write(OTHER, CASE)
        self.base = self.commit()
        self.write(API, "")
        self.ledger(error="lost test")

    def test_duplicate_collapse_and_nested_module_names(self):
        self.write(API, "mod outer { mod a {" + CASE + "} mod b {" + CASE + "} }")
        self.base = self.commit()
        self.move(CASE)
        self.ledger(error="outer::b::check")
        self.write(OTHER, "mod a {" + CASE + "} mod b {" + CASE + "}")
        self.ledger()

    def test_rejects_new_ignore_and_narrower_guards(self):
        for attr in ("#[ignore]", '#[ignore = "later"]', '#[cfg(target_os = "linux")]',
                     '#[cfg_attr(unix, ignore)]'):
            self.move(CASE.replace("fn", attr + "\nfn"))
            self.ledger(error="lost test")
        self.move("#[cfg(unix)] mod outer {" + CASE + "}")
        self.ledger(error="lost test")
        self.move("#![cfg(unix)]\n" + CASE)
        self.ledger(error="lost test")

    def test_cfg_literals_and_guard_removal(self):
        self.write(API, '#[cfg(target_os = "linux")] mod original { ' + CASE + "}")
        self.base = self.commit()
        self.move('#[cfg(target_os = "windows")]' + CASE)
        self.ledger(error="lost test")
        self.move('#[cfg ( target_os="linux" )]' + CASE)
        self.ledger()
        self.move(CASE)
        self.ledger()

    def test_removing_ignore_in_place_requires_edit_permission(self):
        self.write(API, "#[ignore]" + CASE)
        self.base = self.commit()
        self.write(API, CASE)
        self.ledger()
        self.ledger("--no-allow-body-edits", error="check: lost test")

    def test_conjunction_and_disjunction_widening(self):
        self.write(API, '#[cfg(all(test, any(unix, windows)))]' + CASE)
        self.base = self.commit()
        self.move('#[cfg(any(windows, unix, target_os = "none"))]' + CASE)
        self.ledger()
        self.move('#[cfg(unix)]' + CASE)
        self.ledger(error="lost test")

    def test_matching_finds_distinct_compatible_guards(self):
        self.write(API, "#[cfg(unix)] mod a {" + CASE + "} mod b {" + CASE + "}")
        self.base = self.commit()
        self.move("mod c {" + CASE + "} #[cfg(unix)] mod d {" + CASE + "}")
        self.ledger()

    def test_untracked_raw_identifiers_and_macro_templates(self):
        raw = '#[test] pub(crate) fn r#type() { let x = r#"} // {"#; }'
        template = 'macro_rules! make { ($name:ident) => { #[test] fn $name() {} } }'
        source = "mod a { mod b {" + raw + template + "} }"
        self.write(API, source)
        self.base = self.commit()
        self.write(API, "")
        dest = "crates/zams-solve/tests/untracked.rs"
        self.write(dest, source)
        self.ledger()
        self.write(dest, raw + "// " + template)
        self.ledger(error="a::b::$name")
        self.write(dest, template + 'const S: &str = r##"' + raw + '"##;')
        self.ledger(error="a::b::r#type")

    def test_unsigned_manifest_is_rejected(self):
        self.move(CASE.replace("text()", "text2()"))
        self.write("moves.json", "{}")
        self.commit("Record unsigned moves")
        self.ledger("--manifest", "HEAD:moves.json", "--signer-fingerprint", "unknown",
                    error="invalid relocation manifest signature")

    @unittest.skipUnless(shutil.which("ssh-keygen"), "requires SSH signing for Git")
    def test_signed_exception_is_specific_to_body_and_signer(self):
        changed = CASE.replace("text()", "text2()")
        self.move(changed)
        before, = extract_tests(API, CASE)
        after, = extract_tests(OTHER, changed)
        move = {"from": API, "to": OTHER, "name": "check",
                "before_sha256": before.body, "after_sha256": after.body}
        self.write("moves.json", json.dumps({"base": self.base, "relocations": [move]}))
        with tempfile.TemporaryDirectory() as tmp:
            key = Path(tmp) / "signing"
            subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-N", "", "-f", key], check=True)
            public = key.with_suffix(".pub")
            signer = Path(tmp) / "signers"
            signer.write_text("tester " + public.read_text())
            self.git("config", "gpg.format", "ssh")
            self.git("config", "gpg.ssh.allowedSignersFile", str(signer))
            self.git("config", "user.signingkey", str(key))
            self.git("config", "commit.gpgsign", "true")
            self.commit("Authorize one relocation")
            fingerprint = subprocess.check_output(["ssh-keygen", "-lf", public], text=True).split()[1]
            args = ("--manifest", "HEAD:moves.json", "--signer-fingerprint")
            self.ledger(*args, fingerprint)
            self.ledger(*args, "wrong", error="invalid relocation manifest signature")
            self.write(OTHER, "#[should_panic]" + changed)
            self.ledger(*args, fingerprint, error="lost test")
            self.write(OTHER, changed.replace("text2()", "text3()"))
            self.ledger(*args, fingerprint, error="lost test")


if __name__ == "__main__":
    unittest.main()
