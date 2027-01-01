"""Run the charter gates against real diffs in disposable Git repositories."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

from scripts.check_test_migration_ledger import extract_tests


SCRIPTS = Path(__file__).resolve().parents[1]
ROOT = SCRIPTS.parent
SOLVE = "crates/zams-solve/src/"
LIB = SOLVE + "lib.rs"
CAPI = "tools/zams-capi/"
BRIDGE = "tests_icarus_vpi/solver_bridge/"
DEBUG_ASSERTS = ("debug_assert!(ok)", "debug_assert_eq!(a, b)", "debug_assert_ne!(a, b)")


class GateTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.repo = Path(tmp.name)
        # A caller's Git hook may export a work tree or index of its own.
        self.env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
        self.git("init", "--quiet")
        self.git("config", "user.email", "test@example.invalid")
        self.git("config", "user.name", "Gate test")
        self.git("config", "commit.gpgsign", "false")

    def git(self, *args):
        return subprocess.check_output(["git", *args], cwd=self.repo, env=self.env, text=True).strip()

    def commit(self, message="Baseline"):
        self.git("add", "-A")
        self.git("commit", "--quiet", "--allow-empty", "-m", message)
        return self.git("rev-parse", "HEAD")

    def write(self, path, text):
        target = self.repo / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text, encoding="utf-8")

    def copy(self, path):
        target = self.repo / path
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / path, target)

    def copy_workspace(self):
        self.copy("arch/test-dispositions.toml")
        for path in ("Cargo.lock", "Cargo.toml", "VERSION"):
            self.copy(path)
        for manifest in ROOT.glob("crates/*/Cargo.toml"):
            self.copy(manifest.relative_to(ROOT))

    def check(self, *args, error=None, error_code=1):
        proc = subprocess.run(args, cwd=self.repo, env=self.env, capture_output=True,
                              text=True, timeout=30)
        self.assertEqual(proc.returncode, error_code if error else 0, proc.stdout + proc.stderr)
        if error:
            self.assertIn(error, proc.stderr)
        return proc.stderr


class Invariants(GateTest):
    def setUp(self):
        super().setUp()
        self.copy_workspace()

    def invariants(self, base, error=None):
        return self.check(SCRIPTS / "check_invariants.sh", base, error=error)

    def test_only_the_pattern_and_linear_splits_can_change_the_lock(self):
        lock = (self.repo / "Cargo.lock").read_text()
        version = (self.repo / "VERSION").read_text().strip()
        leaf = f'[[package]]\nname = "zams-pattern"\nversion = "{version}"\n\n'
        lin = (f'[[package]]\nname = "zams-lin"\nversion = "{version}"\n'
               'dependencies = [\n "zams-api",\n "zams-pattern",\n]\n\n')
        pattern = lock.replace(lin, "").replace(' "zams-lin",\n', "")
        self.assertEqual(len(pattern.splitlines()), 70)
        old = pattern.replace(leaf, "").replace(' "zams-pattern",\n', "")
        self.assertEqual(len(old.splitlines()), 65)
        self.write("Cargo.lock", old)
        base = self.commit()
        self.write("Cargo.lock", lock)
        self.invariants(base)
        self.write("Cargo.lock", pattern)
        g1 = self.commit("Add pattern")
        self.write("Cargo.lock", lock)
        self.invariants(g1)
        split = self.commit("Add linear solver")
        self.invariants(split)
        for change, error in (
            (lock.replace("1.0.5", "1.0.6"), "unexpected external pins"),
            (lock.replace(' "zams-pattern",', ' "zams-vams",'), "forbidden dependency"),
            (lock.replace("version = 4", "version  = 4"), "Cargo.lock changed"),
        ):
            self.write("Cargo.lock", change)
            for ref in (base, g1, split):
                with self.subTest(error=error, ref=ref):
                    self.invariants(ref, error=error)

    def test_pushed_branch_does_not_use_itself_as_base(self):
        self.write(LIB, "#[test] fn keep_me() {}")
        self.commit()
        with tempfile.TemporaryDirectory() as remote:
            self.git("init", "--quiet", "--bare", remote)
            self.git("remote", "add", "origin", remote)
            self.git("push", "--quiet", "origin", "HEAD:refs/heads/main")
            self.git("checkout", "--quiet", "-b", "topic")
            self.write(LIB, "")
            self.commit("Drop test")
            self.git("push", "--quiet", "-u", "origin", "topic")
            self.assertEqual(self.git("rev-parse", "@{upstream}"), self.git("rev-parse", "HEAD"))
            self.check(SCRIPTS / "check_invariants.sh", error=LIB + " lost tests")
            self.git("push", "--quiet", "origin", "topic:main")
            self.check(SCRIPTS / "check_invariants.sh", error="pass an explicit base")
            for ref in ("HEAD", "origin/main"):
                stderr = self.invariants(ref)
                self.assertIn(self.git("rev-parse", "HEAD"), stderr)
                self.assertIn("warning: explicit base resolves to HEAD", stderr)

    def test_invalid_explicit_base_does_not_fall_back(self):
        base = self.commit()
        self.git("update-ref", "refs/remotes/origin/main", base)
        self.commit("Valid comparison")
        stderr = self.check(SCRIPTS / "check_invariants.sh")
        self.assertIn(base, stderr)
        self.assertNotIn("warning:", stderr)
        for ref in ("missing-ref", ""):
            with self.subTest(ref=ref):
                stderr = self.invariants(ref, error=f"cannot resolve explicit base '{ref}'")
                self.assertNotIn("fatal:", stderr)
                self.assertNotIn(base, stderr)

    def test_moves_stay_out_of_crates(self):
        source = "crates/demo/src/nested/options.rs"
        self.write(source, "fn options() {}")
        self.write("scripts/experiment", "--moves sky130A.moves.toml")
        base = self.commit()
        self.invariants(base)
        self.write(source, 'const OPT: &str = "--moves=FILE";')
        self.invariants(base, error=source)
        self.write(source, "fn options() {}")
        fixture = "crates/demo/tests/a fixture.txt"
        self.write(fixture, "sky130A.moves.toml")
        self.invariants(base, error=fixture)
        self.git("add", fixture)
        self.invariants(base, error=fixture)
        self.write(fixture, "sky130A.movesXtoml")
        self.invariants(base, error=fixture)
        self.git("add", fixture)
        self.invariants(base)
        path = "crates/demo/data/sky130A.moves.toml"
        self.write(path, "")
        self.invariants(base, error=path)

    def test_core_tokens_and_scope(self):
        paths = ("crates/demo/src/nested/file.rs", "tools/runner/src/lib.rs",
                 "tests_icarus_vpi/solver_bridge/src/lib.rs", CAPI + "build.rs",
                 CAPI + "batch/src/lib.rs")
        existing = "unsafe fn existing() {}\n"
        for path in paths:
            self.write(path, existing)
        base = self.commit()
        for path in paths:
            for token in ("unsafe", 'extern "C"', '"ZAMS_CONFIG"', "thread_local!", *DEBUG_ASSERTS):
                with self.subTest(path=path, token=token):
                    self.write(path, existing + token)
                    self.invariants(base, error=path + " added restricted tokens")
            self.write(path, existing + "fn safe() {}")
        self.write("crates/demo/tests/fixture.rs", 'pub unsafe extern "C" fn probe() {}')
        self.git("add", "-A")
        self.invariants(base)

    def test_target_feature_budget_in_crates(self):
        attr = '#[target_feature(enable = "sse2")]\n'
        self.write(LIB, attr + "fn existing() {}")
        base = self.commit()
        self.write(LIB, attr + 'fn existing() { let _ = cfg!(target_feature = "sse2"); }')
        self.invariants(base)
        self.write(LIB, attr * 2 + "fn existing() {}")
        self.invariants(base, error=LIB + " added target_feature")
        self.write(LIB, attr + "fn existing() {}")
        path = "crates/demo/tests/new.rs"
        self.write(path, '#[cfg_attr(unix,\n target_feature /* cpu */ (enable = "avx"))]\nfn f() {}')
        self.invariants(base, error=path)
        self.git("add", path)
        self.write(path, "fn f() {}")
        self.invariants(base, error=path)
        self.git("add", path)
        self.invariants(base)

    def test_widened_target_feature(self):
        for comment in ("", "/* SIMD (x86) */ "):
            with self.subTest(comment=comment):
                source = f'#[target_feature({comment}enable = "avx2")]\nfn existing() {{}}'
                self.write(LIB, source)
                base = self.commit()
                self.write(LIB, source.replace("avx2", "avx2,avx512f"))
                self.invariants(base, error=LIB + " added target_feature")
                self.git("add", LIB)
                self.write(LIB, source)
                self.invariants(base, error=LIB + " added target_feature")

    def test_c_abi_exports_and_existing_constants(self):
        path = CAPI + "ffi/api.rs"
        constant = "const ZAMS_GROUND: usize = 0;\n"
        paths = (path, CAPI + "src/lib.rs")
        for file in paths:
            self.write(file, constant)
        base = self.commit()
        export = 'pub unsafe extern "C" fn zams_entry() {}\n'
        self.invariants(base)
        for file in paths:
            self.write(file, constant + export)
            self.invariants(base, error=file + " added restricted tokens")
            self.write(file, constant)

    def test_c_abi_restricted_tokens(self):
        base = self.commit()
        for path in (CAPI + "src/lib.rs", CAPI + "ffi/exports.rs"):
            for token in ('std::env::var("ZAMS_TEMP")', "thread_local! {}", *DEBUG_ASSERTS):
                with self.subTest(path=path, token=token):
                    self.write(path, token)
                    self.git("add", path)
                    self.invariants(base, error=path + " added restricted tokens")
            self.write(path, "")

    def test_untracked_rust_source(self):
        base = self.commit()
        path = CAPI + "src/new\nmodule.rs"
        self.write(path, 'fn get() { let _ = option_env!("ZAMS_OPTION"); }')
        self.invariants(base, error=path)

    def test_lost_and_renamed_tests_in_every_tree(self):
        test = "#[test]\n#[ignore]\npub fn keep_me() {}\n"
        for path in (CAPI + "src/lib.rs", CAPI + "ffi/unit.rs", "other/test suite.rs"):
            with self.subTest(path=path):
                self.write(path, test)
                base = self.commit()
                self.write(path, test.replace("keep_me", "other_name"))
                self.invariants(base, error="keep_me")
                (self.repo / path).unlink()
                self.invariants(base, error=path + " lost tests")

    def test_rename_does_not_hide_test_loss(self):
        path = CAPI + "ffi/unit.rs"
        self.write(path, "#[test] fn original() {}\n" + "// filler\n" * 10)
        base = self.commit()
        self.git("mv", path, "new.rs")
        self.write("new.rs", "#[test] fn replacement() {}\n" + "// filler\n" * 10)
        self.invariants(base, error="original")

    def test_staged_test_loss_survives_worktree_restore(self):
        source = "#[test] fn keep_me() {}\n"
        self.write(LIB, source)
        base = self.commit()
        for staged in ("", source.replace("keep_me", "other_name"), None):
            with self.subTest(staged=staged):
                if staged is None:
                    (self.repo / LIB).unlink()
                else:
                    self.write(LIB, staged)
                self.git("add", LIB)
                self.write(LIB, source)
                self.invariants(base, error=LIB + " lost tests")
                self.git("add", LIB)
                self.invariants(base)

    def test_preserves_templates_raw_identifiers_and_duplicate_names(self):
        path = "tests/suite.rs"
        declarations = [
            "macro_rules! case { ($name:ident) => { #[test] fn $name() {} } }",
            "#[test] fn r#type() {}",
            "mod one { #[test] fn same() {} }",
            "mod two { #[test] fn same() {} }",
        ]
        self.write(path, "\n".join(declarations))
        base = self.commit()
        for lost in declarations:
            with self.subTest(lost=lost):
                self.write(path, "\n".join(d for d in declarations if d != lost))
                self.invariants(base, error="lost tests")

    def test_whole_commit_range_including_bodies(self):
        for phrase in ("Fixes #123", "CLOSES  #9", "reSolves\t#21", "Fix #1",
                       "fixed: Org-1/repo.v2_3#42", "Close: #2", "closed org/repo#3",
                       "resolve #4", "RESOLVED: #5"):
            with self.subTest(phrase=phrase):
                base = self.commit()
                self.commit("Subject\n\nBody " + phrase)
                self.commit("Later clean commit")
                self.invariants(base, error=phrase)

    def test_no_match_outside_range_or_across_messages(self):
        base = self.commit("Fixes #1")
        self.commit("#22 is still open")
        self.commit("Fixes")
        self.commit("Refs #42 and prefixes #111")
        self.invariants(base)


class TestDispositions(GateTest):
    ledger = "arch/test-dispositions.toml"
    approval = "arch/decisions.md"
    feature = SOLVE + "legacy.rs"
    implementation = "pub fn legacy_response() -> i32 { 42 }"
    source = "crates/zams-solve/tests/old.rs"
    dest = "crates/zams-solve/tests/new.rs"
    attic_crates = ("attic/crates/zams-dead", "crates/zams-api/attic/crates/zams-dead")
    case = "#[test] fn response() { assert_eq!(zams_solve::legacy::legacy_response(), 42); }"
    oracle = "#[test] fn independent() { assert_eq!(6 * 7, 42); }"

    def setUp(self):
        super().setUp()
        self.copy_workspace()
        self.record("")  # This fixture has its own append-only move history.
        self.write(LIB, "pub mod legacy;")
        self.write(self.feature, self.implementation)
        self.write(self.source, self.case)
        self.refs = f'["{self.dest}::independent"]'
        self.grant = (f"Founder approves removal of {self.feature}::legacy_response "
                      f"and {self.source}::response with oracles {self.refs}")
        self.write(self.approval, self.grant)
        self.base = self.commit()
        self.digest = next(extract_tests(self.source, self.case)).body
        common = f'from = "{self.source}"\nname = "response"\nbody_sha256 = "{self.digest}"\n'
        self.move = f'[[move]]\n{common}to = "{self.dest}"\n'
        self.removal = (f'[[feature_removal]]\n{common}feature = "{self.feature}::legacy_response"\n'
                        f'authorization = "{self.approval}"\noracles = {self.refs}\n')

    def record(self, rows):
        self.write(self.ledger, "schema = 1\n" + rows)

    def verify(self, error=None):
        self.check(sys.executable, SCRIPTS / "check_test_migration_ledger.py", self.base, error=error)

    def invariants(self, error=None):
        self.check(SCRIPTS / "check_invariants.sh", self.base, error=error)

    def retire(self):
        self.record(self.removal)
        (self.repo / self.source).unlink()
        (self.repo / self.feature).unlink()
        self.write(LIB, "")
        self.write(self.dest, self.oracle)

    def test_move_preserves_tokens_and_cannot_mask_a_staged_change(self):
        self.record(self.move)
        (self.repo / self.source).unlink()
        formatted = self.case.replace("42", "/* new layout */ 42")
        self.write(self.dest, formatted)
        self.verify()
        self.invariants()
        self.write(self.dest, self.case.replace("42", "43"))
        self.git("add", "-A")
        self.write(self.dest, formatted)
        self.invariants("incompatible or reused move")
        self.git("add", self.dest)
        self.invariants()

    def test_move_into_test_module_preserves_harness_coverage(self):
        dest = SOLVE + "regression.rs"
        self.record(self.move.replace(self.dest, dest))
        (self.repo / self.source).unlink()
        self.write(dest, self.case)
        self.write(LIB, "#[cfg(test)] mod regression;")
        self.verify()
        for guard in ("not(test)", "all(test, unix)", 'all(test, feature = "extra")'):
            with self.subTest(guard=guard):
                self.write(LIB, f"#[cfg({guard})] mod regression;")
                self.verify("incompatible or reused move")

    def test_move_cannot_reuse_a_copy_or_narrow_coverage(self):
        self.record(self.move)
        self.write(self.dest, self.case)
        self.verify("source test still present")
        (self.repo / self.source).unlink()
        for change in ("#[ignore]", "#[should_panic]", "#[cfg(unix)]"):
            self.write(self.dest, change + self.case)
            self.verify("incompatible or reused move")
        self.write(self.dest, self.case.replace("response()", "other()"))
        self.verify("expected one reachable direct test")
        self.write(self.dest, self.case)
        self.record(self.move * 2)
        self.verify("reused move")
        self.record(self.move.replace(self.digest, "0" * 64))
        self.verify("body_sha256 mismatch")

    def test_move_requires_a_root_relative_member_match(self):
        self.write("Cargo.toml", '[workspace]\nmembers = ["crates/*"]\n')
        (self.repo / self.source).unlink()
        for directory in self.attic_crates:
            with self.subTest(directory=directory):
                dest = directory + "/tests/new.rs"
                self.write(directory + "/Cargo.toml", '[package]\nname = "zams-dead"\n')
                self.write(dest, self.case)
                self.record(self.move.replace(self.dest, dest))
                self.verify(f"{dest}::response: expected one reachable direct test")

        # A nested member is reachable when the root actually declares its full path.
        self.write("Cargo.toml", '[workspace]\nmembers = ["crates/*", "crates/*/attic/crates/*"]\n')
        self.verify()

    def test_approved_oracles_require_a_root_relative_member_match(self):
        self.write("Cargo.toml", '[workspace]\nmembers = ["crates/*"]\n')
        destinations = [d + "/tests/new.rs" for d in self.attic_crates]
        self.write(self.approval, "\n".join(self.grant.replace(self.dest, d) for d in destinations))
        self.base = self.commit()
        self.retire()
        for directory, dest in zip(self.attic_crates, destinations):
            with self.subTest(directory=directory):
                self.write(directory + "/Cargo.toml", '[package]\nname = "zams-dead"\n')
                self.write(dest, self.oracle)
                self.record(self.removal.replace(self.dest, dest))
                self.verify(f"{dest}::independent: expected one reachable direct test")

    def test_recursive_member_glob_fails_even_after_a_match(self):
        self.write("Cargo.toml", '[workspace]\nmembers = ["crates/*", "crates/**"]\n')
        self.verify("unsupported recursive workspace member pattern")

    def test_unknown_stale_or_unverified_dispositions_fail_closed(self):
        self.verify()
        for text, error in (("[[skip]]", "unknown schema"), ("[move]", "expected [[move]]"),
                            (self.move + "verified = true", "move requires"),
                            (self.move.replace("response", "missing"), "expected one reachable"),
                            (self.move.replace(self.digest, "bad"), "invalid body_sha256")):
            with self.subTest(text=text):
                self.record(text)
                self.verify(error)
        (self.repo / self.ledger).unlink()
        self.verify(self.ledger)

    def test_feature_removal_is_scoped_and_history_cannot_be_replayed(self):
        self.retire()
        self.verify()
        self.invariants()
        self.base = self.commit("Retire legacy response")
        self.verify()
        self.record("")
        self.verify("history changed")
        self.record(self.removal * 2)
        self.verify("expected one reachable direct test")
        self.record(self.removal)
        (self.repo / self.dest).unlink()
        self.verify("independent: lost test")

    def test_feature_and_test_must_both_be_deleted(self):
        self.retire()
        self.write(self.source, self.case)
        self.verify("source test still present")
        (self.repo / self.source).unlink()
        for path in (self.feature, SOLVE + "renamed.rs"):
            self.write(path, self.implementation)
            self.verify("feature still defined")
            (self.repo / path).unlink()
        self.write(SOLVE + "renamed.rs", self.implementation.replace("legacy_response", "renamed"))
        self.verify("implementation still present")
        (self.repo / (SOLVE + "renamed.rs")).unlink()
        self.record(self.removal.replace(self.digest, "0" * 64))
        self.verify("body_sha256 mismatch")
        self.record(self.removal * 2)
        self.verify("duplicate disposition")

    def test_removed_function_cannot_move_outside_crates(self):
        self.retire()
        path = "tools/probe/src/lib.rs"
        self.write(path, self.implementation)
        self.commit("Move the implementation into a tool")
        self.verify("feature still defined in " + path)
        self.write(path, self.implementation.replace("legacy_response", "renamed"))
        self.verify("implementation still present in " + path)
        self.invariants("feature still defined in " + path)

    def reject_call_evidence(self, body):
        case = "#[test] fn response() { " + body + " }"
        self.write(self.source, case)
        self.base = self.commit()
        self.retire()
        self.record(self.removal.replace(self.digest, next(extract_tests(self.source, case)).body))
        self.verify("cannot verify the tested production function")

    def test_unrelated_deleted_function_and_comment_are_insufficient(self):
        self.reject_call_evidence("assert_eq!(6 * 7, 42); /* legacy_response() */")

    def test_local_definition_is_not_a_call(self):
        self.reject_call_evidence("fn legacy_response() -> i32 { 42 }")

    def test_call_to_a_shadowing_local_function_is_insufficient(self):
        self.reject_call_evidence("fn legacy_response() -> i32 { 42 } assert_eq!(legacy_response(), 42);")

    def test_method_is_not_a_call_to_the_production_function(self):
        self.write(LIB, "pub mod legacy; pub struct Other; "
                   "impl Other { pub fn legacy_response(self) -> i32 { 42 } }")
        self.reject_call_evidence("assert_eq!(zams_solve::Other.legacy_response(), 42);")

    def test_item_cfg_cannot_justify_a_loss(self):
        self.write(self.feature, "#[cfg(any())] " + self.implementation)
        self.base = self.commit()
        self.retire()
        self.verify("cannot verify the tested production function")

    def test_unreachable_base_feature_cannot_justify_a_loss(self):
        self.write(LIB, "#[cfg(test)] mod legacy;")
        self.base = self.commit()
        self.retire()
        self.verify("expected a base production function")

    def test_authorization_must_be_specific_and_already_in_the_base(self):
        self.write(self.approval, self.grant.replace("::response", "::other"))
        self.base = self.commit()
        self.retire()
        self.write(self.approval, self.grant)
        self.verify("missing base Founder or Charter authorization")
        self.record(self.removal.replace(f'authorization = "{self.approval}"', ""))
        self.verify("feature_removal requires")

    def test_grant_without_oracle_names_is_insufficient(self):
        self.write(self.approval, self.grant.split(" with oracles")[0])
        self.base = self.commit()
        self.retire()
        self.verify("missing base Founder or Charter authorization")

    def test_unapproved_oracle_cannot_replace_or_supplement_the_approved_one(self):
        self.retire()
        self.write(self.dest, self.oracle + "#[test] fn vacuous() { assert!(true); }")
        self.write(self.approval, self.grant.replace("::independent", "::vacuous"))
        for refs in (f'["{self.dest}::vacuous"]', f'["{self.dest}::independent", "{self.dest}::vacuous"]'):
            self.record(self.removal.replace(self.refs, refs))
            self.verify("missing base Founder or Charter authorization")

    def test_charter_grant_and_multiple_oracles(self):
        refs = f'["{self.dest}::independent", "{self.dest}::second"]'
        self.write(self.approval, self.grant.replace("Founder", "Charter").replace(self.refs, refs))
        self.base = self.commit()
        self.retire()
        self.verify("missing base Founder or Charter authorization")
        self.record(self.removal.replace(self.refs, refs))
        self.verify("expected one reachable direct test")
        self.write(self.dest, self.oracle + "#[test] fn second() { assert_eq!(40 + 2, 42); }")
        self.verify()

    def test_all_oracles_must_be_reachable_independent_and_runnable(self):
        self.retire()
        ref = f'"{self.dest}::independent"'
        for refs in ("", ref + ", " + ref):
            self.record(self.removal.replace(ref, refs))
            self.verify("distinct replacement oracles")
        self.record(self.removal.split("oracles")[0])
        self.verify("feature_removal requires")
        self.record(self.removal)
        for case in ("#[ignore]" + self.oracle, "#[cfg(any())]" + self.oracle,
                     "#[test] fn independent() {}", self.case.replace("fn response", "fn independent")):
            self.write(self.dest, case)
            self.verify("independent runnable replacement oracle")


class CrateRootCopies(GateTest):
    """The exception is for redundant routes, never for a missing definition."""

    manifest = "crates/demo/Cargo.toml"
    cargo = '[package]\nname = "demo"\n[[bin]]\nname = "demo"\npath = "entry.rs"\n'
    root = "crates/demo/entry.rs"
    wrapper = "crates/demo/tests/a.rs"
    include = 'include!("../entry.rs");'
    case = "#[test] fn check() { assert!(true); }"

    def setUp(self):
        super().setUp()
        self.copy("arch/test-dispositions.toml")
        self.write(self.manifest, self.cargo)
        self.write(self.root, self.case)
        self.write(self.wrapper, self.include)

    def verify(self, base, *, count=None, fail=False):
        result = subprocess.run([sys.executable, SCRIPTS / "check_test_migration_ledger.py", base],
                                cwd=self.repo, env=self.env, text=True, capture_output=True,
                                timeout=30)
        self.assertEqual(result.returncode, int(fail), result.stdout + result.stderr)
        if fail:
            self.assertIn("lost test", result.stderr)
        elif count:
            self.assertIn(f"deduplicated {count} crate-root include copies", result.stdout)
        else:
            self.assertNotIn("deduplicated", result.stdout)

    def remove_wrapper(self):
        base = self.commit()
        self.write(self.wrapper, "")
        return base

    def test_direct_and_unchanged_include_first(self):
        self.verify(self.commit())
        self.verify(self.remove_wrapper(), count=1)

    def test_cfg_subsumption(self):
        self.write(self.wrapper, "#[cfg(unix)] " + self.include)
        self.verify(self.remove_wrapper(), count=1)

    def test_disjoint_cfg(self):
        self.write(self.wrapper, "#[cfg(unix)] " + self.include)
        base = self.remove_wrapper()
        self.write(self.root, "#[cfg(windows)] " + self.case)
        self.verify(base, fail=True)

    def test_changed_sibling_must_be_excluded_by_the_include_guard(self):
        for guard, fail in (("test", False), ("not(test)", True), ("unix", True)):
            with self.subTest(guard=guard):
                sibling = f"#[cfg({guard})] mod live {{ use std::io::Read; }}"
                self.write(self.wrapper, "#[cfg(not(test))] " + self.include + sibling)
                base = self.commit()
                self.write(self.wrapper, sibling.replace("Read", "Write"))
                self.verify(base, count=1, fail=fail)

    def test_survivor_must_run_by_default(self):
        base = self.remove_wrapper()
        for setting in ('required-features = ["extra"]', 'test = false', 'harness = false'):
            with self.subTest(setting=setting):
                self.write(self.manifest, self.cargo + setting)
                self.verify(base, fail=True)

    def test_shared_non_root_include(self):
        self.write("crates/demo/common.rs", self.case)
        self.write(self.root, 'include!("common.rs");')
        self.write(self.wrapper, 'include!("../common.rs");')
        self.verify(self.remove_wrapper(), fail=True)

    def test_identical_body_in_another_file_cannot_disappear(self):
        other = "crates/demo/src/lib.rs"
        self.write(other, self.case)
        base = self.remove_wrapper()
        self.write(other, "")
        self.verify(base, fail=True)

    def test_no_survivor_or_new_ignore_or_edited_body(self):
        base = self.remove_wrapper()
        edited = self.case.replace("true", "false")
        for replacement in ("", "#[ignore]" + self.case, "mod moved {" + edited + "}",
                            "#[should_panic]" + self.case):
            with self.subTest(replacement=replacement):
                self.write(self.root, replacement)
                self.verify(base, fail=True)
        self.write(self.root, self.case)
        base = self.commit()
        self.write(self.root, "")
        self.verify(base, fail=True)

    def test_permutation_and_second_bin_cannot_cover_itself(self):
        other = "crates/demo/src/bin/bin2.rs"
        self.write(other, 'include!("../../entry.rs");')
        base = self.commit()
        for removed, kept, source in ((self.wrapper, other, 'include!("../../entry.rs");'),
                                      (other, self.wrapper, self.include)):
            self.write(removed, "")
            self.write(kept, source)
            self.verify(base, count=1)
        self.write(other, 'include!("../../entry.rs");')
        self.write(self.wrapper, "")
        self.write(self.manifest, self.cargo.split("[[bin]]")[0])
        self.verify(base, fail=True)

    def test_in_crate_glob_shadowing_and_distinct_namespaces(self):
        self.write(self.root, "mod support { pub fn limit() {} } use support::*;" + self.case)
        self.write(self.wrapper, self.include + "fn limit() {}")
        self.verify(self.remove_wrapper(), fail=True)
        self.write(self.wrapper, self.include + "mod limit {}")
        self.verify(self.remove_wrapper(), count=1)

    def test_external_glob(self):
        self.write(self.root, "use other::*;" + self.case)
        self.verify(self.remove_wrapper(), fail=True)

    def test_prelude_and_dependency_shadowing(self):
        self.write(self.manifest, self.cargo + '\n[dependencies]\nother-crate = "1"')
        for item in ("type String = u8;", "struct String;", "mod std {}", "struct u8;",
                     "fn drop() {}", "mod other_crate {}"):
            with self.subTest(item=item):
                self.write(self.wrapper, self.include + item)
                self.verify(self.remove_wrapper(), fail=True)

    def test_prelude_size_and_alignment_functions(self):
        for name in ("size_of", "size_of_val", "align_of", "align_of_val"):
            with self.subTest(name=name):
                self.write(self.wrapper, self.include + f"fn {name}() {{}}")
                self.verify(self.remove_wrapper(), fail=True)

    def test_anonymous_trait_import(self):
        self.write(self.root, "mod extra { pub trait Extra {} }" + self.case)
        self.write(self.wrapper, self.include + "use extra::Extra as _;")
        self.verify(self.remove_wrapper(), fail=True)

    def test_named_trait_import_affects_child_module(self):
        self.write(self.root, "mod extra; mod child;")
        self.write("crates/demo/extra.rs", "pub trait Extra {}")
        self.write("crates/demo/child.rs", "use super::*;" + self.case)
        self.write(self.wrapper, self.include + "use extra::Extra;")
        self.verify(self.remove_wrapper(), fail=True)

    def test_unchanged_include_cannot_hide_a_shadowing_wrapper(self):
        self.write("crates/demo/tests/b.rs", self.include)
        self.write(self.wrapper, self.include + "use std::io::Read;")
        self.verify(self.remove_wrapper(), fail=True)

    def test_library_self_alias_must_remain_in_place(self):
        lib = "crates/demo/src/lib.rs"
        alias = "extern crate self as demo;"
        self.write(self.root, "mod child;")
        self.write("crates/demo/child.rs", self.case)
        self.write(self.wrapper, "")
        self.write(lib, alias + self.include)
        base = self.commit()
        self.write(lib, "")
        self.verify(base, fail=True)
        self.write(self.root, "")
        self.write(lib, alias + '#[path = "../child.rs"] mod child;')
        self.verify(base, count=1)

    def test_unproven_wrapper_effects(self):
        for item in ("macro_rules! m { () => {} }", "#[macro_use] mod m {}",
                     "#[global_allocator] static A: X = X;", "extern crate other;",
                     "trait Extra {}", "use foo::*;", "use unresolved::Type;",
                     "use std::io::Read;", "impl Other {}", "struct X; impl Extra for X {}"):
            with self.subTest(item=item):
                self.write(self.wrapper, self.include + item)
                self.verify(self.remove_wrapper(), fail=True)


class WorkspaceLock(GateTest):
    def setUp(self):
        super().setUp()
        self.copy_workspace()
        self.copy("arch/track-locks.toml")
        self.write("crates/zams-detmath/src/lib.rs", "#![forbid(unsafe_code)]")
        self.write("crates/zams-pattern/src/lib.rs", "#![forbid(unsafe_code)]")
        self.write("crates/zams-lin/src/lib.rs", "#![forbid(unsafe_code)]")
        self.base = self.commit()
        self.lock = (self.repo / "Cargo.lock").read_text()

    def gates(self, lock, error=None):
        self.write("Cargo.lock", lock)
        self.check(sys.executable, SCRIPTS / "check_workspace_dag.py", "--base", self.base, error=error)
        self.check(SCRIPTS / "check_invariants.sh", self.base, error=error)

    def test_workspace_additions_use_declared_package_names(self):
        version = (self.repo / "VERSION").read_text()
        manifest = (self.repo / "Cargo.toml").read_text()
        lock = self.lock
        for name in ("zams-ir", "zams-dae", "zams-front"):
            directory = "crates/" + name.removeprefix("zams-")
            manifest = manifest.replace("members = [", f'members = ["{directory}",')
            self.write(directory + "/Cargo.toml", f'[package]\nname = "{name}"\nversion.workspace = true\n')
            self.write(directory + "/src/lib.rs", "#![forbid(unsafe_code)]")
            lock += f'\n[[package]]\nname = "{name}"\nversion = "{version}"\n'
        self.write("Cargo.toml", manifest)
        self.gates(self.lock, "missing workspace packages")
        self.gates(lock)

    def test_explicit_members_cannot_overlap_exclusions(self):
        self.write("tools/evil/Cargo.toml", '[package]\nname = "evil"\n')
        for exclusion in ("tools/evil", "./tools/evil/", "tools"):
            with self.subTest(exclusion=exclusion):
                self.write("Cargo.toml", '[workspace]\nmembers = ["crates/*", "tools/evil"]\n'
                           f'exclude = ["{exclusion}"]\n')
                self.gates(self.lock, "explicit workspace member tools/evil overlaps exclude")

    def test_glob_members_use_literal_root_relative_exclusions(self):
        self.write("tools/evil/Cargo.toml", '[package]\nname = "evil"\n')
        workspace = '[workspace]\nmembers = ["crates/*", "tools/*"]\n'
        for exclusion in ("evil", "ev*", "*/evil", "tools/e*"):
            with self.subTest(exclusion=exclusion):
                self.write("Cargo.toml", workspace + f'exclude = ["{exclusion}"]\n')
                self.check(sys.executable, SCRIPTS / "check_workspace_dag.py",
                           error="workspace member outside crates: tools/evil")
        self.write("Cargo.toml", workspace + 'exclude = ["zams-api", "./tools/evil/"]\n')
        self.gates(self.lock)

    def test_explicit_member_prefix_cannot_hide_an_excluded_child(self):
        self.write("crates/zams-api/child/Cargo.toml", '[package]\nname = "child"\n')
        self.write("Cargo.toml", '[workspace]\nmembers = ["crates/zams-api", "crates/zams-api/ch*"]\n'
                   'exclude = ["crates/zams-api/child"]\n')
        self.gates(self.lock, "explicit workspace member crates/zams-api/child overlaps exclude")

    def test_undeclared_local_and_incomplete_external(self):
        self.gates(self.lock + '\n[[package]]\nname = "zams-pattern"\nversion = "1"\n',
                   "undeclared or duplicate workspace package zams-pattern")
        for field in ("checksum", "source"):
            self.gates(self.lock + f'{field} = "unexpected"\n', "unexpected external pins")

    def test_exact_external_multiset(self):
        first = "[[package]]" + self.lock.split("[[package]]")[1]
        for lock in (self.lock + first, self.lock + first.replace("cfg-if", "fourth"),
                     self.lock.replace(first, "")):
            self.gates(lock, "unexpected external pins")
        for name in ("cfg-if", "libloading", "windows-link"):
            package = self.lock.split(f'name = "{name}"', 1)[1].split("[[package]]")[0]
            for field in ("version", "source", "checksum"):
                with self.subTest(package=name, field=field):
                    changed = package.replace(f'{field} = "', f'{field} = "changed-')
                    self.gates(self.lock.replace(package, changed, 1), f"unexpected external pins for ['{name}']")


class TrackLocks(GateTest):
    def setUp(self):
        super().setUp()
        self.copy_workspace()
        self.copy("arch/track-locks.toml")
        self.write("crates/zams-detmath/src/lib.rs", "#![forbid(unsafe_code)]")
        self.write("crates/zams-pattern/src/lib.rs", "#![forbid(unsafe_code)]")
        self.write("crates/zams-lin/src/lib.rs", "#![forbid(unsafe_code)]")
        self.write(SOLVE + "condense.rs", "fn old() {}")
        self.base = self.commit()

    def dag(self, *args, error=None):
        self.check(sys.executable, SCRIPTS / "check_workspace_dag.py", "--base", self.base,
                   *args, error=error)

    def test_ban_is_unconditional_and_cannot_be_removed(self):
        self.write("tools/zams-fuzz/src/main.rs", "")
        self.dag(error="banned path tools/zams-fuzz")
        path = "arch/track-locks.toml"
        policy = (ROOT / path).read_text()
        for key in ("tools/zams-fuzz", "condense/", "schur_ddm.rs", "hb.rs", "hb/", "S2"):
            with self.subTest(key=key):
                self.write(path, policy.replace(key, "other"))
                self.dag(error="invalid Rev 3.0 R3.6 track locks")

    def test_ban_covers_dangling_symlink_and_unpopulated_submodule(self):
        path = "tools/zams-fuzz"
        (self.repo / "tools").mkdir()
        (self.repo / path).symlink_to("missing")
        self.commit("Add dangling symlink")
        self.dag(error="banned path " + path)
        (self.repo / path).unlink()
        self.git("update-index", "--add", "--cacheinfo", f"160000,{self.base},{path}")
        self.git("commit", "--quiet", "-m", "Replace symlink with gitlink")
        self.dag(error="banned path " + path)

    def test_track_requires_explicit_base_for_committed_edits(self):
        path = SOLVE + "condense.rs"
        self.write(path, "fn changed() {}")
        self.commit("Edit locked solver code")
        self.check(sys.executable, SCRIPTS / "check_workspace_dag.py", "--track", "S1",
                   error="--track requires --base", error_code=2)
        self.dag("--track", "S1", error="S1 feature work excluded in " + path)

    def test_s1_and_s2_locks_allow_retirement_and_unrelated_paths(self):
        self.dag("--track", "S1")
        for path in ("condense.rs", "condense/deep/new.rs", "schur_ddm.rs"):
            self.write(SOLVE + path, "fn new() {}")
            for track in ("S1", "S2"):
                self.dag("--track", track, error=f"{track} feature work excluded in {SOLVE}{path}")
            (self.repo / (SOLVE + path)).unlink()
        self.write(SOLVE + "condense_extra.rs", "")
        self.dag("--track", "S2", "--post-f4b")

    def test_hb_is_locked_only_after_f4b(self):
        for path in ("hb.rs", "hb/new.rs"):
            self.write(SOLVE + path, "fn new() {}")
            self.dag("--track", "S2")
            self.dag("--track", "S2", "--post-f4b", error="feature work excluded in " + SOLVE + path)
            (self.repo / (SOLVE + path)).unlink()


class DocsLock(GateTest):
    def setUp(self):
        super().setUp()
        # Supply the inputs to the version gate, without changing the checkout.
        self.copy_workspace()
        for path in ("scripts/check_docs.sh", "scripts/workspace_lock.py", "scripts/cargo_toml.py",
                     "scripts/check_docs_bench_sep.py", "scripts/check_workspace_dag.py", "scripts/rust_source.py",
                     "crates/zams-cli/src/cosim/map/schema.rs",
                     "docs/cosim-checks.md", BRIDGE + "Cargo.lock",
                     BRIDGE + "Cargo.toml"):
            self.copy(path)
        for path in (ROOT / "tools").glob("*/Cargo.lock"):
            self.copy(path.relative_to(ROOT))

    def test_root_requires_pattern_and_exact_pins(self):
        lock = (self.repo / "Cargo.lock").read_text()
        self.write("Cargo.lock", lock.replace('name = "zams-pattern"', 'name = "zams-api"'))
        self.check("./scripts/check_docs.sh", error="Cargo.lock: undeclared or duplicate workspace package")
        self.write("Cargo.lock", lock.replace("1.0.5", "1.0.6"))
        self.check("./scripts/check_docs.sh", error="Cargo.lock: unexpected external pins")
        self.write("Cargo.lock", lock)
        manifest = (self.repo / "Cargo.toml").read_text()
        self.write("Cargo.toml", manifest.replace("crates/zams-pattern", "crates/zams-api"))
        self.check("./scripts/check_docs.sh", error="expected workspace members")

    def test_rejects_stale_zams_packages_and_new_external_crates(self):
        bridge = BRIDGE + "Cargo.lock"
        lock = (ROOT / bridge).read_text()
        version = (ROOT / "VERSION").read_text()
        self.write(bridge, lock.replace(f'version = "{version}"', 'version = "0.0.0"', 1))
        self.check("./scripts/check_docs.sh", error=bridge + ": expected Zams package versions")
        self.write(bridge, lock + '\n[[package]]\nname = "extra"\nversion = "1.0.0"\n'
                   'source = "registry+https://example.invalid"\n')
        self.check("./scripts/check_docs.sh", error=bridge + ": unexpected external crates ['extra']")

    def test_root_pin_checked_even_if_bridge_matches(self):
        for path in ("Cargo.lock", BRIDGE + "Cargo.lock"):
            self.write(path, (ROOT / path).read_text().replace("4e7648", "000000"))
        self.check("./scripts/check_docs.sh", error="Cargo.lock: unexpected external pins for ['cfg-if']")

    def test_requires_bridge_lock(self):
        bridge = BRIDGE + "Cargo.lock"
        (self.repo / bridge).unlink()
        self.check("./scripts/check_docs.sh", error=bridge + ": missing required lockfile")

    def test_rejects_changed_or_duplicate_external_pins(self):
        bridge = BRIDGE + "Cargo.lock"
        lock = (self.repo / bridge).read_text()
        error = bridge + ": unexpected external crates"
        for field, value in (("version", "99.0.0"), ("source", "git+https://example.invalid/repo"),
                             ("checksum", "0" * 64), ("checksum", None)):
            with self.subTest(field=field, value=value):
                line = next(s for s in lock.splitlines() if s.startswith(f'{field} = "'))
                changed = f'{field} = "{value}"' if value else ""
                self.write(bridge, lock.replace(line, changed, 1))
                self.check("./scripts/check_docs.sh", error=error)
        first_package = lock.split("[[package]]", 2)[1]
        self.write(bridge, lock + "\n[[package]]" + first_package)
        self.check("./scripts/check_docs.sh", error=error)

    def test_rejects_non_path_bridge_dependency(self):
        manifest = BRIDGE + "Cargo.toml"
        text = (self.repo / manifest).read_text()
        self.write(manifest, text.replace("[dependencies]", '[dependencies]\nextra = "1"'))
        self.check("./scripts/check_docs.sh", error=manifest + ": expected a path dependency for extra")


class Lane4(GateTest):
    def setUp(self):
        super().setUp()
        self.write(LIB, "mod circuit {}\n")

    def lock(self, base, *blocked, allow=False):
        args = ["--allow-lane4"] if allow else []
        stderr = self.check(sys.executable, SCRIPTS / "check_lane4_lock.py", base, *args,
                            error="Lane 4 protected paths" if blocked else None)
        if blocked:
            self.assertEqual(stderr.split("\n", 1)[1], "\n".join(sorted(blocked)) + "\n")
        if allow:
            self.assertIn("Lane 4 lock BYPASSED (--allow-lane4)", stderr)

    def test_base_requires_top_level_circuit_even_on_clean_diff(self):
        self.write(LIB, "// mod circuit {}\nmod outside { mod circuit {} }\n")
        base = self.commit()
        for state in ("clean", "added"):
            with self.subTest(state=state):
                if state == "added":
                    self.write(LIB, "mod circuit {}\n")
                self.check(sys.executable, SCRIPTS / "check_lane4_lock.py", base,
                           error="Lane 4 lock failed: no mod circuit in base " + LIB)

    def test_solver_library_target(self):
        manifest = "crates/zams-solve/Cargo.toml"
        package = '[package]\nname = "zams-solve"\n'
        self.write(manifest, package)
        base = self.commit()
        self.write(manifest, package + '[[test]]\npath = "tests/overlay.rs"\n')
        self.lock(base)
        self.write(manifest, package + '[lib]\npath = "src/lib.rs"\n')
        self.lock(base)
        for redirected in (package + "[lib]\npath = 'src/alternate.rs'\n",
                           'lib.path = "src/alternate.rs"\n' + package):
            with self.subTest(redirected=redirected):
                self.write(manifest, redirected)
                self.lock(base, manifest)
        (self.repo / manifest).unlink()
        self.lock(base, manifest)

    def test_direct_edits_deletes_additions_and_override(self):
        paths = [SOLVE + name for name in (
            "circuit.rs", "window.rs", "integrate.rs", "checkpoint.rs", "tral.rs",
            "dormancy.rs", "array_dormancy.rs", "driver_breaks.rs", "osdi.rs",
            "noise.rs", "circuit_components.rs", "tral_checkpoint.rs", "sparse_lu.rs",
            "sparse_lu_tests.rs", "sparse_lu/nested/lu.rs", "condense/deep/solver.rs",
            "ccc/plan.rs", "osdi/mismatch.rs",
        )] + ["crates/zams-osdi/Cargo.toml", "crates/zams-cli/src/sim/windows.rs"]
        for path in paths:
            self.write(path, "// original")
        base = self.commit()
        self.lock(base)
        for path in paths:
            self.write(path, "// changed")
        (self.repo / paths[0]).unlink()
        added = "crates/zams-osdi/tests/sample.dat"
        self.write(added, "fixture")
        self.git("add", added)
        self.lock(base, *paths, added)
        self.lock(base, allow=True)

    def test_renames_in_both_directions_with_unusual_names(self):
        old = SOLVE + "ccc/old\tfile.rs"
        new = SOLVE + "ccc/new\nfile.rs"
        self.write(old, "// outward")
        self.write("unlocked file.rs", "// inward")
        base = self.commit()
        self.git("mv", old, "moved.rs")
        self.git("mv", "unlocked file.rs", new)
        self.assertEqual(self.git("diff", "--name-status", "-M", "-z", base).count("R100"), 2)
        self.lock(base, old, new)

    def test_recursive_module_path_and_include_closure(self):
        self.write(LIB, '''
            #[path = ""]
            mod circuit {
                pub(crate) mod /* ordinary module */ first;
                #[path = /* override */ "custom/selected.rs"] pub mod other;
                include!("circuit.rs");
                mod inline { pub mod leaf; }
            }
        ''')
        files = {
            "first.rs": "mod nested;",
            "first/nested/mod.rs": "pub(super) mod leaf;",
            "first/nested/leaf.rs": "",
            "custom/selected.rs": '#[path = "../linked.rs"] mod link;',
            "linked.rs": 'include! { /* fragment */ r#"pieces/part.inc"# }',
            "pieces/part.inc": 'include!("../linked.rs");',
            "circuit.rs": "mod from_include;",
            "from_include.rs": "",
            "inline/leaf.rs": "",
            "checkpoint.rs": '#[path="saved.rs"] mod saved;',
            "saved.rs": "",
        }
        for name, body in files.items():
            self.write(SOLVE + name, body)
        base = self.commit()
        for name, body in files.items():
            self.write(SOLVE + name, body + "\n// edited")
        self.lock(base, *(SOLVE + name for name in files))

    def test_new_untracked_closure_member(self):
        self.write(LIB, '#[path = ""] mod circuit { mod extra; }')
        base = self.commit()
        self.write(SOLVE + "extra.rs", "fn extra() {}")
        self.lock(base, SOLVE + "extra.rs")

    def test_removed_and_added_edges_in_circuit_block(self):
        self.write(LIB, "mod circuit { mod old; }\n")
        old, new = SOLVE + "circuit/old.rs", SOLVE + "circuit/new.rs"
        self.write(old, "// preserved")
        base = self.commit()
        self.git("mv", old, new)
        self.write(LIB, "mod circuit { mod new; }\n")
        self.commit("Move module")
        self.lock(base, LIB, old, new)

    def test_circuit_block_only(self):
        self.write(LIB, "mod circuit { fn f() {} }")
        base = self.commit()
        self.write(LIB, "mod circuit { fn added() {} }")
        self.lock(base, LIB)

    def test_clean_diff_outside_circuit(self):
        lib = '''
            pub mod outside;
            #[path = ""]
            mod circuit {
                // mod commented;
                /* /* nested */ include!("ignored.rs"); */
                const TEXT: &str = r#"} mod decoy; {"#;
                fn nested() { if true {} }
                pub mod member;
            }
            mod after;
        '''
        self.write(LIB, lib)
        self.write(SOLVE + "member.rs", "")
        base = self.commit()
        self.write(LIB, lib + "\npub mod extra;\n")
        for name in ("outside", "commented", "ignored", "decoy", "after", "extra",
                     "osdi_adjoint", "passive/noise", "nested/sparse_lu"):
            self.write(SOLVE + name + ".rs", "// unrelated")
        self.write("crates/zams-osdi-extra/src/lib.rs", "")
        self.write("crates/zams-cli/src/sim/other.rs", "")
        self.git("add", "-A")
        self.lock(base)
        self.write(SOLVE + "member.rs", "// protected")
        self.lock(base, SOLVE + "member.rs")


if __name__ == "__main__":
    unittest.main()
