"""Exercise overlay discovery, drift and libtest checks without building Rust targets."""
import json
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


class OverlayGen(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.script = root / "scripts/dev/overlay_gen.py"
        self.script.parent.mkdir(parents=True)
        shutil.copyfile(Path(__file__).resolve().parents[1] / "dev/overlay_gen.py", self.script)
        self.workspace = root / "Cargo.toml"
        self.workspace.write_text('[workspace]\nmembers = ["crates/zams-cli", "crates/zams-api"]\n')
        for short in ("cli", "api"):
            crate = root / "crates" / f"zams-{short}"
            (crate / "tests").mkdir(parents=True)
            (crate / "Cargo.toml").write_text(f'[package]\nname = "{crate.name}"\n')
        self.tests = root / "crates/zams-cli/tests"
        self.api = root / "crates/zams-api"
        self.cargo = self.tests.parent / "Cargo.toml"
        self.overlay = self.tests / "overlay/mono_cli_a.rs"

    def run_gen(self, mode, success=True):
        result = subprocess.run([sys.executable, "-I", self.script, mode],
                                capture_output=True, text=True)
        self.assertNotIn("Traceback", result.stderr)
        self.assertEqual(result.returncode == 0, success, result.stderr)
        if not success:
            self.assertNotIn("t0.sh", result.stdout)
        return result.stdout

    def assert_partition(self, files, folded):
        for name, code in files.items():
            path = self.tests / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(code)
        output = self.run_gen("--generate")
        modules = [line for line in self.overlay.read_text().splitlines() if line.startswith("mod ")]
        self.assertEqual(modules, [f"mod {name};" for name in sorted(folded)])
        expected = {p.stem for p in self.tests.glob("*.rs")} - set(folded)
        expected.update(p.parent.name for p in self.tests.glob("*/main.rs"))
        expected.add("mono_cli_a")
        self.assertCountEqual(output.splitlines()[-1].split(" --test ")[1:], expected)
        self.assertEqual(output, self.run_gen("--check"))

    def test_serial_cli_matches_t3_pool(self):
        scripts = Path(__file__).resolve().parents[1]
        overlay = runpy.run_path(str(scripts / "dev/overlay_gen.py"))
        pool = runpy.run_path(str(scripts / "run_t3_pool.py"))
        cli = {path.stem for path in overlay["CLI_TESTS"].glob("*.rs")}
        self.assertEqual(overlay["SERIAL_CLI"], pool["SERIAL_LANE"] & cli)

    def test_partition(self):
        files = {
            "portable.rs": '#![cfg(unix)]\n// crate::example\nconst CODE: &str = r#"fn main() {}"#;',
            "other.rs": "#[test] fn check() {}",
            "root.rs": "use crate::helper;",
            "nested.rs": '#[path = "support/helper.rs"] mod helper;',
            "support/helper.rs": 'include!("nested.rs");',
            "support/nested.rs": "fn f() { crate::something(); }",
            "implicit.rs": "mod support;",
            "support/mod.rs": "mod inner;",
            "support/inner.rs": "use crate::tools;",
            "library.rs": '#[path = "../src/bin/tool.rs"] mod tool;',
            "entry.rs": 'include!("../src/main.rs");',
            "absolute.rs": 'include!(concat!(env!("CARGO_MANIFEST_DIR"), "/src/lib.rs"));',
            "recursion.rs": "#![recursion_limit = \"512\"]",
            "nightly.rs": "#![feature(test)]",
            "symbol.rs": "#[unsafe(no_mangle)] fn foo() {}",
            "export.rs": '#[export_name = "name"] fn f() {}',
            "macros.rs": "#[macro_export] macro_rules! x {}",
            "allocator.rs": "#[global_allocator] static A: T = T;",
            "executable.rs": "fn main() {}",
            "commercial_bench_suite.rs": "",
            "v1_vx_live_bench.rs": "",
            "acmi_bench_report.rs": "",
            "directory/main.rs": "",
            "paths.rs": "fn f() { module_path!(); }",
            "fixture.rs": "fn f() { file!(); }",
            "child.rs": 'Command::new(env::current_exe().unwrap()).args(["--exact", "f"]);',
            "scratch_a.rs": 'env::temp_dir().join(format!("same-{}", id));',
            "scratch_b.rs": 'env::temp_dir().join(format!("same-{pid}"));',
            "model_a.rs": '#[path = "support/model.rs"] mod model;',
            "model_b.rs": '#[path = "support/model.rs"] mod model;',
            "support/model.rs": 'Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("{}-lib-{}", pkg, pid));',
        }
        self.assert_partition(files, ["other", "portable"])
        self.assertIn("test = false", self.cargo.read_text())
        self.assertFalse((self.overlay.parent / "main.rs").exists())

    def test_current_exe_anywhere_in_source_closure(self):
        self.assert_partition({
            "safe.rs": 'Command::new("other").arg("--exact");',
            "split.rs": 'let exe = current_exe()?; Command::new(exe).args(["--exact", "f"]);',
            "variable.rs": 'Command::new(env::current_exe()?).args(["--exact", NAME]);',
            "indirect.rs": '#[path = "support/process.rs"] mod process;',
            "support/process.rs": 'include!("launch.rs");',
            "support/launch.rs": "use std::env::current_exe as executable;",
            "raw_ident.rs": '#[path = "support/launch.rs"] mod r#type;',
            "embedded.rs": 'const RUNNER: &str = r#"std::env::current_exe()?"#;',
        }, ["safe"])

    def test_process_global_state_and_timing(self):
        self.assert_partition({
            "safe.rs": 'Command::new("child").env("X", "Y").current_dir("dir");',
            "set.rs": 'unsafe { std::env::set_var("X", "Y"); }',
            "remove.rs": 'env::remove_var("X");',
            "chdir.rs": 'std::env::set_current_dir("dir")?;',
            "panic.rs": "mod support;",
            "support/mod.rs": "use std::panic::set_hook as install;",
            "suite_l3_speed.rs": "#[test] fn measure() {}",
            "other_speed.rs": "",
            "tiny_bench.rs": "",
            "measure.rs": "let duration = start.elapsed();",
            "timed.rs": "#[bench] fn run() {}",
        }, ["safe"])

    def test_unresolved_scratch(self):
        self.assert_partition({
            "literal.rs": 'env::temp_dir().join("unique");',
            "template.rs": 'env::temp_dir().join(format!("case-{id}"));',
            "target.rs": 'Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("job-{}", id()));',
            "thread.rs": "handle.join().unwrap();",
            "saved.rs": 'let dir = env::temp_dir(); dir.join("child");',
            "fixed.rs": 'Path::new("/tmp/fixed");',
            "dynamic.rs": 'env::temp_dir().join(name);',
            "indirect.rs": 'root.join(&name);',
            "computed.rs": 'root.join("prefix".to_owned() + suffix);',
            "transformed.rs": 'env::temp_dir().join(format!("fixed-{n}").replace("fixed", name));',
            "no_prefix.rs": 'env::temp_dir().join(format!("{name}"));',
            "formatted.rs": 'env::temp_dir().join(format!("case-{id:08x}"));',
            "cargo.rs": 'Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("id-{:?}", id));',
            "indirect_cargo.rs": 'let base = option_env!("CARGO_TARGET_TMPDIR").map(PathBuf::from);',
            "helper.rs": '#[path = "support/scratch.rs"] mod scratch;',
            "support/scratch.rs": 'test_dir::create(prefix);',
        }, ["literal", "template", "target", "thread", "indirect", "computed"])

    def test_scoped_scratch_and_helper_isolation(self):
        helper = Path(__file__).resolve().parents[2] / "crates/zams-cli/tests/support/test_dir.rs"
        body = helper.read_text()
        shared = '#[path = "support/test_dir.rs"] mod test_dir; test_dir::create("same").join(file);'
        self.assert_partition({
            "a.rs": shared,
            "b.rs": shared,
            "support/test_dir.rs": body,
            "unrelated.rs": '#[path = "other/test_dir.rs"] mod test_dir;',
            "other/test_dir.rs": body,
            "direct.rs": shared + 'env::temp_dir().join(name);',
        }, ["a", "b"])
        for change in ("std::env::set_var", "env::current_exe()", "std::env::temp_dir()"):
            (self.tests / "support/test_dir.rs").write_text(body + change)
            self.run_gen("--check", success=False)

    def test_staged_cli_requires_exact_source_before_registration(self):
        original = self.cargo.read_bytes()
        (self.tests / "one.rs").touch()
        self.run_gen("--generate")
        self.cargo.write_bytes(original)
        self.assertIn("staged source only", self.run_gen("--check"))
        self.assertEqual(self.cargo.read_bytes(), original)
        self.run_gen("--verify-bijection", success=False)
        self.overlay.write_text("stale")
        self.run_gen("--check", success=False)

    def test_compiled_bijection(self):
        verify = runpy.run_path(str(self.script))["verify_bijection"]
        crate = self.tests.parent
        mapping = {(crate, "one"): ((crate, "mono_cli_a"), "one::")}
        cargo = "\n".join(json.dumps({
            "reason": "compiler-artifact", "manifest_path": str(self.cargo),
            "target": {"kind": ["test"], "name": name}, "executable": name,
        }) for name in ("one", "mono_cli_a"))
        old = "nested::a: test\n"
        new = "one::" + old
        with patch("subprocess.check_output", side_effect=[cargo, old, old, new, new]):
            verify(mapping)
        for full, ignored in [("", ""), (new, ""), (new * 2, new), (new + "extra: test\n", new)]:
            with self.subTest(full=full, ignored=ignored), self.assertRaises(ValueError):
                with patch("subprocess.check_output", side_effect=[cargo, old, old, full, ignored]):
                    verify(mapping)
        with patch("subprocess.check_output", return_value=cargo.splitlines()[0]):
            with self.assertRaisesRegex(ValueError, "missing targets"):
                verify(mapping)

    def test_invalid_module_names_and_missing_children(self):
        self.assert_partition({
            "_ok2.rs": "",
            "bad-name.rs": "",
            "2bad.rs": "",
            "match.rs": "",
            "gen.rs": "",
            "_.rs": "",
            "missing.rs": "#[cfg(windows)] mod windows;",
            "explicit.rs": '#[path = "missing/file.rs"] mod detail;',
            "include_missing.rs": 'include!("missing/support.rs");',
            "include_dynamic.rs": 'include!(env!("GENERATED"));',
        }, ["_ok2"])

    def test_workspace_discovery(self):
        (self.api / "tests/new.rs").touch()
        extra = self.api.parent / "zams-extra"
        (extra / "tests").mkdir(parents=True)
        (extra / "Cargo.toml").write_text('[package]\nname = "zams-extra"\n')
        (extra / "tests/added.rs").touch()
        self.assertEqual(self.run_gen("--generate").splitlines()[-1], "t0.sh --test mono_api_a")
        self.workspace.write_text('[workspace]\nmembers = ["crates/*"]\nexclude = ["crates/zams-cli"]\n')
        (self.tests / "excluded.rs").touch()
        output = self.run_gen("--generate")
        self.assertEqual(output.splitlines()[-1], "t0.sh --test mono_api_a --test mono_extra_a")
        self.assertEqual(output, self.run_gen("--check"))

    def test_validate_late_member_before_writing(self):
        (self.tests / "one.rs").touch()
        original = self.cargo.read_bytes()
        stray = self.api / "tests/overlay/unexpected.rs"
        stray.parent.mkdir()
        stray.touch()
        self.run_gen("--generate", success=False)
        self.assertEqual(self.cargo.read_bytes(), original)
        self.assertFalse(self.overlay.parent.exists())

        stray.unlink()
        with (self.api / "Cargo.toml").open("a") as out:
            out.write("# BEGIN generated by scripts/dev/overlay_gen.py\n")
        self.run_gen("--generate", success=False)
        self.assertEqual(self.cargo.read_bytes(), original)
        self.assertFalse(self.overlay.parent.exists())

    def test_retire_last_folded_target(self):
        original = self.cargo.read_bytes()
        source = self.tests / "one.rs"
        source.touch()
        self.run_gen("--generate")
        source.write_text("env::current_exe()?;")
        self.run_gen("--check", success=False)
        self.assertTrue(self.overlay.exists())
        self.run_gen("--generate")
        self.assertEqual(self.cargo.read_bytes(), original)
        self.assertFalse(self.overlay.exists())
        self.assertEqual(self.run_gen("--check").splitlines()[-1], "t0.sh --test one")
        self.overlay.write_text("// handwritten")
        self.run_gen("--generate", success=False)
        self.assertEqual(self.overlay.read_text(), "// handwritten")

    def test_drift_and_regeneration(self):
        (self.tests / "one.rs").touch()
        self.run_gen("--check", success=False)
        self.assertFalse(self.overlay.exists())
        self.run_gen("--generate")
        with self.cargo.open("a") as out:
            out.write('\n[[bench]]\nname = "keep"\n')
        original = self.cargo.read_text()
        self.run_gen("--generate")
        self.assertEqual(self.cargo.read_text(), original)
        (self.tests / "two.rs").touch()
        self.run_gen("--check", success=False)
        self.assertNotIn("mod two;", self.overlay.read_text())
        self.run_gen("--generate")
        self.assertIn("mod two;", self.overlay.read_text())
        self.overlay.write_text("stale")
        self.run_gen("--check", success=False)
        self.run_gen("--generate")
        self.cargo.write_text(original.replace("test = false", "test = true"))
        self.run_gen("--check", success=False)
        self.run_gen("--generate")
        self.assertEqual(self.cargo.read_text(), original)
        self.run_gen("--check")
        with self.cargo.open("a") as out:
            out.write('\n[[test]]\nname = "mono_cli_old"\n')
        self.run_gen("--check", success=False)
        self.cargo.write_text(original)
        (self.overlay.parent / "mono_cli_old.rs").touch()
        self.run_gen("--check", success=False)


if __name__ == "__main__":
    unittest.main()
