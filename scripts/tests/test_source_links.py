"""Exercise the Rust source link guard on real, untracked nested packages."""

import sys
import unittest

from scripts.tests.test_charter_gates import GateTest, SCRIPTS


class SourceLinks(GateTest):
    def setUp(self):
        super().setUp()
        self.write("crates/demo/Cargo.toml", '[package]\nname="demo"\n')
        self.write("crates/demo/src/lib.rs", "")
        self.write("crates/demo/src/nested/file.rs", "")

    def guard(self, error=None):
        self.check(sys.executable, SCRIPTS / "check_source_links.py", error=error)

    def test_tokens_in_both_trees(self):
        for path, prefix in (("crates/demo/tests/a/b.rs", "../../"),
                             ("tools/x/src/deep/b.rs", "../../../../crates/demo/")):
            for statement in ('::core::include /* gap */ ! { r##"{}src/lib.rs"##, }',
                              '#[path /*x*/ = "{}src/nested/file.rs"] mod thing;',
                              '#[cfg_attr(unix, path = "{}src/lib.rs")] mod thing;',
                              'r#include!["{}tests/../src/lib.rs"];'):
                with self.subTest(path=path, statement=statement):
                    self.write(path, statement.replace("{}", prefix))
                    self.guard(error=path)
            self.write(path, "")

    def test_nonliteral_even_when_disabled(self):
        for value in ('include!(concat!("foo", "bar"));', 'include!(FILE);',
                      '#[path = concat!("x", "y")] mod test;',
                      '#[cfg_attr(unix, path = env!("FILE"))] mod test;'):
            with self.subTest(value=value):
                self.write("tools/nested/test.rs", "#[cfg(any())]" + value)
                self.guard(error="nonliteral")

    def test_comments_literals_and_fixture_files(self):
        self.write("crates/demo/tests/check.rs", '''
            /* /* nested */ include!(BAD); */
            // #[path = "../src/lib.rs"]
            const SAMPLE: &str = r###"include!(concat!("x"));"###;
            include_str!("../src/lib.rs");
            #[path = "fixtures/helpers.rs"] mod helpers;
            include!("fixtures/data.inc");
        ''')
        self.guard()
        self.write("crates/demo/tests/fixtures/data.inc", 'include!("../../src/lib.rs");')
        self.guard(error="data.inc")

    def test_inline_module_resolution(self):
        self.write("crates/demo/tests/a.rs", 'mod nested { #[path="../../src/lib.rs"] mod x; }')
        self.guard(error="a.rs")

    def test_target_paths_in_nested_manifests(self):
        package = '[package]\nname = "batch"\n'
        for kind in ("[lib]", "[[bin]]", "[[test]]", "[[bench]]", "[[example]]"):
            with self.subTest(kind=kind):
                self.write("tools/capi/batch/Cargo.toml", package + kind +
                           '\nname = "alias"\npath = "../../../crates/demo/src/nested/file.rs"')
                self.guard(error="another package")
        self.write("tools/capi/batch/Cargo.toml", package +
                   '[dependencies]\ndemo = { path = "../../../crates/demo" }')
        self.guard()

    def test_same_package_and_nonstandard_target_roots(self):
        self.write("crates/demo/Cargo.toml", '[package]\nname = "demo"\n'
                   '[[test]]\nname = "copy"\npath = "src/lib.rs"')
        self.guard(error="shares crate root")
        self.write("crates/demo/Cargo.toml", '[package]\nname = "demo"\n[lib]\npath = "entry.rs"')
        self.write("tools/tool/Cargo.toml", '[package]\nname = "tool"\n'
                   '[[bin]]\nname = "copy"\npath = "../../crates/demo/entry.rs"')
        self.guard(error="shares crate root")


if __name__ == "__main__":
    unittest.main()
