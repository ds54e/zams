# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: zams contributors
"""Exercise the T3 runner end to end without Cargo, a Rust toolchain or a network."""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from scripts import run_t3_pool as runner


SCRIPT = Path(runner.__file__).resolve()
SERIAL = ("suite_l3_frontend", "workflow", "v0270_fst_surfer",
          "suite_l3_speed", "emir_pdn_scaling", "dwr_transient_cli", "zams_solve",
          "v025_complexity")
PARALLEL = ("alpha", "beta", "gamma")

STUB = r'''#!/usr/bin/env python3
import json
import os
from pathlib import Path
import sys
import time

root = Path(os.environ["STUB_ROOT"])
fault = os.environ["FAULT"]
name = Path(__file__).name
record = dict(start=time.monotonic_ns(), args=sys.argv[1:], cwd=os.getcwd(),
              tmp=os.environ["TMPDIR"], target=os.environ["CARGO_TARGET_DIR"],
              incremental=os.environ["CARGO_INCREMENTAL"], jobs=os.environ["CARGO_BUILD_JOBS"],
              flags=os.environ["RUSTFLAGS"])


def summary(passed, ignored=0, failed=0, filtered=0):
    status = "FAILED" if failed else "ok"
    print(f"test result: {status}. {passed} passed; {failed} failed; {ignored} ignored; "
          f"0 measured; {filtered} filtered out; finished in 0.02s")


if name == "cargo":
    stage = "doc" if "--doc" in sys.argv else "build"
    (root / stage).write_text(json.dumps(record))
    if stage == "doc":
        summary(4, 1)
        summary(3)
        sys.exit(101 if fault == "doc" else 0)
    print((root / "artifacts").read_text(), end="")
    sys.exit(101 if fault == "build" else 0)

record.update(manifest=os.environ["CARGO_MANIFEST_DIR"],
              target_tmp=os.environ["CARGO_TARGET_TMPDIR"])
assert Path(record["target_tmp"]).is_dir()
# Exclusive creation catches simultaneous and accidental reuse.
(Path(record["tmp"]) / "unique").touch(exist_ok=False)
if fault == "barrier" and name in ("alpha", "beta"):
    (root / (name + ".ready")).touch()
    deadline = time.monotonic() + 5
    while len(list(root.glob("*.ready"))) < 2:
        assert time.monotonic() < deadline, "parallel binaries did not overlap"
        time.sleep(0.01)
    time.sleep(0.05)
if fault == "barrier" and name == "gamma":
    # Keep one worker occupied after its peer has drained the queue.
    time.sleep(0.1)
record["end"] = time.monotonic_ns()
(root / (name + ".json")).write_text(json.dumps(record))
if name == "alpha":
    if fault == "fail":
        print("diagnostic on stdout")
        print("diagnostic on stderr", file=sys.stderr)
        summary(1, failed=1)
        sys.exit(101)
    if fault == "silent":
        sys.exit(0)
    if fault == "truncated":
        print("test result: ok. 1 passed; 0 failed;")
        sys.exit(0)
    if fault == "duplicate":
        summary(2)
    if fault == "exit":
        summary(2)
        sys.exit(101)
    summary(2, 1, failed=int(fault == "false_success"), filtered=int(fault == "filter"))
else:
    summary(1)
'''


class PoolTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.manifest = self.root / "crate"
        self.manifest.mkdir()
        (self.manifest / "Cargo.toml").touch()
        self.target = self.root / "custom target"
        self.env = dict(os.environ, STUB_ROOT=str(self.root), TMPDIR=str(self.root),
                        PATH=str(self.root) + os.pathsep + os.environ["PATH"],
                        CARGO_TARGET_DIR=str(self.target), CARGO_INCREMENTAL="0",
                        CARGO_BUILD_JOBS="13", RUSTFLAGS="-C test-flag")
        for name in ("cargo", *PARALLEL, *SERIAL):
            path = self.root / name
            path.write_text(STUB)
            path.chmod(0o755)
        self.artifacts(("alpha",))

    def artifacts(self, names):
        def artifact(name, test=True, executable=True):
            return dict(reason="compiler-artifact", package_id="path+file:///crate#pkg@1.2.3",
                        target=dict(name=name, kind=["test"]), profile=dict(test=test),
                        executable=str(self.root / name) if executable else None,
                        manifest_path=str(self.manifest / "Cargo.toml"))

        messages = [artifact("skip", test=False), artifact("skip2", executable=False)]
        messages.extend(artifact(name) for name in names)
        messages.append(messages[-1])  # Repeated artifact must not double count.
        messages.append(dict(reason="build-finished", success=True))
        (self.root / "artifacts").write_text("".join(json.dumps(m) + "\n" for m in messages))

    def invoke(self, *args, fault="", success=False, stdin=""):
        report = self.root / "report.json"
        proc = subprocess.run(
            [sys.executable, SCRIPT, "--json-report", report, *args],
            env=dict(self.env, FAULT=fault), cwd=self.root, timeout=20,
            capture_output=True, text=True, input=stdin,
        )
        self.assertEqual(proc.returncode == 0, success, proc.stdout + proc.stderr)
        data = json.loads(report.read_text())
        self.assertEqual(data["ok"], success, data)
        self.assertEqual(bool(data["errors"]), not success)
        return proc, data

    def read(self, name):
        return json.loads((self.root / name).read_text())

    def test_isolation_aggregation_and_serial_barrier(self):
        self.artifacts((*SERIAL, *reversed(PARALLEL)))
        proc, data = self.invoke("--pool-workers", "2", "--test-threads", "3",
                                 "--expect-binaries", "11", "--expect-passed-min", "12",
                                 fault="barrier", success=True)
        for key, value in dict(binary_count=11, total_passed=12, total_failed=0,
                               total_ignored=1, doctest_passed=7).items():
            self.assertEqual(data[key], value)
            self.assertIn(f"{key}={value}", proc.stdout)
        for key in ("build_s", "pool_exec_s", "serial_exec_s", "doctest_s", "total_wall_s"):
            self.assertGreater(data[key], 0)
        cargo = ["test", "--offline", "--locked", "--workspace"]
        build, doc = self.read("build"), self.read("doc")
        self.assertEqual(build["args"], cargo + ["--no-run", "--message-format=json"])
        self.assertEqual(doc["args"], cargo + ["--doc"])
        records = {name: self.read(name + ".json") for name in (*PARALLEL, *SERIAL)}
        for record in (build, doc, *records.values()):
            self.assertEqual(record["incremental"], "0")
            self.assertEqual(record["target"], str(self.target))
            self.assertEqual(record["flags"], "-C test-flag")
            self.assertEqual(record["jobs"], "13")
        self.assertEqual(len({r["tmp"] for r in records.values()}), len(records))
        for name, record in records.items():
            self.assertFalse(Path(record["tmp"]).exists())
            self.assertEqual(record["target_tmp"], str(self.target / "tmp" / f"pkg-{name}"))
            self.assertEqual(record["cwd"], str(self.manifest))
            self.assertEqual(record["manifest"], str(self.manifest))
            self.assertEqual(record["args"], [] if name in SERIAL else ["--test-threads=3"])
        parallel = [records[n] for n in PARALLEL]
        self.assertLess(max(r["start"] for r in parallel[:2]), min(r["end"] for r in parallel[:2]))
        self.assertGreaterEqual(parallel[2]["start"], min(r["end"] for r in parallel[:2]))
        end = max(r["end"] for r in parallel)
        for record in sorted((records[n] for n in SERIAL), key=lambda r: r["start"]):
            self.assertGreaterEqual(record["start"], end)
            end = record["end"]
        self.assertGreaterEqual(doc["start"], end)

    def test_exit_101_includes_binary_and_both_streams(self):
        proc, data = self.invoke(fault="fail")
        self.assertEqual(data["total_failed"], 1)
        for text in ("alpha", "101", "diagnostic on stdout", "diagnostic on stderr"):
            self.assertIn(text, proc.stderr)
        self.assertFalse(Path(self.read("alpha.json")["tmp"]).exists())

    def test_summary_required_even_on_success(self):
        for fault in ("silent", "truncated", "duplicate"):
            with self.subTest(fault=fault):
                proc, _ = self.invoke(fault=fault)
                self.assertIn("alpha", proc.stderr)

    def test_filtered_out(self):
        proc, data = self.invoke(fault="filter")
        self.assertEqual(data["total_filtered_out"], 1)
        self.assertIn("1 filtered out", proc.stderr)

    def test_nested_exact_child_does_not_replace_or_inflate_parent(self):
        child = ("running 1729 tests\nrunning 1 test\n"
                 "test result: ok. 1 passed; 0 failed; 0 ignored; 0 measured; 1728 filtered out\n")
        parent = "test result: ok. 1724 passed; 0 failed; 5 ignored; 0 measured; 0 filtered out\n"
        counts, errors = runner.parse_summaries(child + parent)
        self.assertEqual(errors, [])
        self.assertEqual((counts["passed"], counts["ignored"], counts["filtered_out"]), (1724, 5, 0))
        for bad in (child, child + child, child.replace("running 1 test\n", "") + parent,
                    child.replace("1728", "17") + parent,
                    child + parent.replace("1724", "1"), child.replace("0 failed", "1 failed") + parent):
            with self.subTest(output=bad):
                self.assertTrue(runner.parse_summaries(bad)[1])

    def test_exit_status_and_failed_count_are_independent(self):
        for fault in ("false_success", "exit", "doc", "build"):
            with self.subTest(fault=fault):
                proc, _ = self.invoke(fault=fault)
                self.assertIn({"doc": "doctests", "build": "Cargo build"}.get(fault, "alpha"),
                              proc.stderr)

    def test_expectations(self):
        proc, _ = self.invoke("--expect-binaries", "2")
        self.assertIn("expected 2 binaries", proc.stderr)
        # 2 binary passes and 7 doctest passes must not satisfy this threshold.
        proc, _ = self.invoke("--expect-passed-min", "3")
        self.assertIn("expected at least 3 passed", proc.stderr)

    def test_empty_build_cannot_pass(self):
        self.artifacts(())
        proc, _ = self.invoke()
        self.assertIn("no test binaries", proc.stderr)
        self.assertFalse((self.root / "doc").exists())

    def test_skip_build_requires_one_successful_stream_and_still_runs_docs(self):
        stream = (self.root / "artifacts").read_text()
        incomplete = stream[:stream.rindex('{"reason": "build-finished"')]
        for bad in (incomplete, stream.replace('"success": true', '"success": false'), stream * 2):
            self.invoke("--skip-build", stdin=bad)
        self.assertFalse((self.root / "alpha.json").exists())
        _, data = self.invoke("--skip-build", stdin=stream, success=True)
        self.assertFalse((self.root / "build").exists())
        self.assertEqual(data["total_passed"], 2)
        self.assertEqual(data["doctest_passed"], 7)

    def test_defaults_and_cargo_metadata(self):
        _, data = self.invoke(success=True)
        cpus = os.cpu_count() or 1
        workers = min(8, max(1, cpus // 3))
        self.assertEqual(data["pool_workers"], workers)
        self.assertEqual(data["test_threads"], max(2, cpus // workers))
        binary, = data["binaries"]
        self.assertEqual(binary["package_id"], "path+file:///crate#pkg@1.2.3")
        self.assertEqual(binary["name"], "alpha")
        self.assertEqual(binary["kind"], ["test"])
        self.assertEqual(binary["manifest_dir"], str(self.manifest))
        self.assertEqual(binary["lane"], "parallel")

    def test_lpt_and_reproducible_shuffle(self):
        hints = runner.DURATION_HINTS
        self.assertEqual(len(hints), 20)
        items = [runner.Binary("pkg", n, ["test"], "/crate", n)
                 for n in (*PARALLEL, *SERIAL, *hints)]
        lpt, serial = runner.schedule(items, "lpt", 0)
        self.assertEqual([b.name for b in lpt[:20]], sorted(hints, key=hints.get, reverse=True))
        self.assertCountEqual([b.name for b in serial], SERIAL)
        shuffled, tail = runner.schedule(items, "shuffled", 101)
        self.assertEqual(tail, serial)
        self.assertCountEqual(shuffled, lpt)
        self.assertEqual(runner.schedule(reversed(items), "shuffled", 101), (shuffled, tail))
        self.assertNotEqual(runner.schedule(items, "shuffled", 202)[0], shuffled)


if __name__ == "__main__":
    unittest.main()
