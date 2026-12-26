"""Exercise overlay discovery and drift checks without building Rust targets."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


class OverlayGen(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.script = root / "scripts/dev/overlay_gen.py"
        self.script.parent.mkdir(parents=True)
        shutil.copyfile(Path(__file__).resolve().parents[1] / "dev/overlay_gen.py", self.script)
        for short in ("detmath", "osdi", "vams", "solve", "cli"):
            crate = root / "crates" / f"zams-{short}"
            (crate / "tests").mkdir(parents=True)
            (crate / "Cargo.toml").write_text(f'[package]\nname = "{crate.name}"\n')
        self.tests = root / "crates/zams-cli/tests"
        self.cargo = self.tests.parent / "Cargo.toml"
        self.overlay = self.tests / "overlay/mono_cli_a.rs"

    def run_gen(self, mode, success=True):
        result = subprocess.run([sys.executable, "-I", self.script, mode],
                                capture_output=True, text=True)
        self.assertNotIn("Traceback", result.stderr)
        self.assertEqual(result.returncode == 0, success, result.stderr)
        return result.stdout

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
        for name, code in files.items():
            path = self.tests / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(code)
        output = self.run_gen("--generate")
        modules = [line for line in self.overlay.read_text().splitlines() if line.startswith("mod ")]
        self.assertEqual(modules, ["mod other;", "mod portable;"])
        expected = {p.stem for p in self.tests.glob("*.rs")} - {"other", "portable"}
        expected.update(("mono_cli_a", "directory"))
        self.assertCountEqual(output.splitlines()[-1].split(" --test ")[1:], expected)
        self.assertIn("test = false", self.cargo.read_text())
        self.assertFalse((self.overlay.parent / "main.rs").exists())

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
