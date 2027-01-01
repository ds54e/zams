# SPDX-License-Identifier: Apache-2.0
"""Replay a table-driven mock CLI in the real sandbox and inject one fault at a time.

Set ZAMS_BIN to also replay a built CLI. ZAMS_EXPECTED_SHA defaults to HEAD.
"""
import contextlib
import io
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch
import zipfile

from scripts import check_cold_start_sandbox as cold


SHA = "0123456789abcdef" * 2 + "01234567"
VERSION = "9.8.7"
DIGEST = "ab" * 32
# The environment is stripped, so the responses and faults are part of the program.
MOCK = """#!{python} -IS
import json, os, sys
args = sys.argv[1:]
bad = [k for k in os.environ if k.startswith(("CARGO", "RUST", "ZAMS", "LD_")) or "TOKEN" in k]
if bad or os.listdir(os.environ["HOME"]) or os.listdir(os.environ["XDG_CONFIG_HOME"]):
    sys.exit(98)
if os.path.basename(os.getcwd()) != "work" or not os.path.samefile(os.path.join(os.getcwd(), ".."), os.path.dirname(os.environ["HOME"])):
    sys.exit(97)
{hook}
code, out, err = json.loads({table!r}).get(json.dumps(args), [99, "", "unexpected " + repr(args)])
root = os.path.dirname(os.environ["HOME"])
sys.stdout.write(out.replace("@ROOT@", root))
sys.stderr.write(err)
sys.exit(code)
"""


def key(*args):
    return json.dumps(args)


def csv(header, rows):
    return "\n".join([header, *(",".join(map(repr, map(float, row))) for row in rows)]) + "\n"


def report(code=0, **fields):
    return {"schema": "zams.result/3", "zams_version": VERSION, "git_sha": SHA, "exit_code": code, **fields}


def responses():
    """Closed-form results for each command of a correct CLI."""
    drain = 0.5 + (math.sqrt(1 + 4 * 10 * 1.3) - 1) / 20
    ac, noise, tran = [], [], []
    for i in range(41):
        f = 10 ** (3 + i / 10)
        h = 1 / complex(1, math.tau * f * 1e-6)
        ac.append((f, h.real, h.imag, abs(h), 0))
    for i in range(21):
        f = 10 ** (3 + i / 5)
        psd = 4 * 1.380649e-23 * 300.15 * 500
        noise.append((f, psd / (1 + (math.tau * f * 500e-9) ** 2), 4 * psd))
    for i in range(1, 101):
        t = i * 5e-8
        tran.append((t, 1 - 1e3 * math.expm1(1e-3) * math.exp(-t / 1e-6)))
    sweeps = {
        "dc": csv("source_value,v(out)", [(v, 0.75 * v) for v in (0, 0.5, 1, 1.5, 2)]),
        "ac": csv("frequency_hz,real(v(out)),imag(v(out)),magnitude,phase_deg", ac),
        "noise": csv("frequency_hz,output_psd,input_psd", noise),
        "tran": csv("time_s,v(out)", tran),
        "chain": csv("time_s,v(a),v(out)", [(0, 1.2, 0), (1e-9, 0, 1.2)]),
    }
    table = {
        key("--version"): [0, f"zams {VERSION}\n", ""],
        key("sim", "--help"): [0, "Usage: zams sim\n\nRun a deck.\n", ""],
        key("demo"): [0, "demo\n", ""],
        key("demo", "--json"): [0, report(runs=[
            {"measurements": {"divider_v": 1.0}},
            {"measurements": {"rc_at_1us_v": 0.63194, "rc_final_v": 0.99326}}]), ""],
        key("pdk", "doctor", "--json"): [0, report(summary={
            "ok": False, "error": "no OSDI engines installed",
            "osdi_dir": "@ROOT@/bin/third_party/osdi", "cache_dir": "@ROOT@/cache/zams"}), ""],
        key("op", "--netlist", "op.sp"): [
            0, csv("v(d),v(vdd),i(vdd)", [(drain, 1.8, -(1.8 - drain) / 1e4)]), ""],
        key("cert", "chain.sp", "--probe", "out", "--thread-set", "1,4", "--json"): [0, report(
            status="PASS", verdict="PASS",
            summary={"thread_set": [1, 4], "max_ulp_diff": 0, "waveform_digest": DIGEST},
            checks=[{"name": name, "status": "PASS", "value": 0}
                    for name in ("D0StrictZeroUlp", "D1SameBinaryCrossThread")]), ""],
    }
    for name, args in cold.SWEEPS.items():
        table[key(*args)] = [0, sweeps[name], ""]
        for threads in cold.THREADS:
            table[key(*args, "--threads", threads)] = [0, sweeps[name], ""]
    gate = ("sim", "--netlist", "floating_gate.sp", "--probe", "v(in),v(fg),i(VDD)")
    note = "passive charge closure at fg (1 floating component(s), Q_0 = 0, artificial shunt 0.0 S)\n"
    table[key(*gate)] = [0, csv("time_s,v(in),v(fg),i(vdd)", [(0.01, 1, .75, -6.25e-6), (1, 1, .75, -6.25e-6)]), note]
    table[key(*gate, "--json")] = [0, report(resolved_policy={"permanent_shunt_siemens": 0}), note]
    table[key(*gate, "--strict-dc-float")] = [4, "", "singular matrix: no DC path to ground at fg\n"]
    error = "zams: invalid capacitance: c1: linear capacitance matrix is not positive semidefinite at node out\n"
    table[key("negative_cap.sp")] = [3, "", error]
    table[key("sim", "--netlist", "negative_cap.sp", "--probe", "v(out)")] = [3, "", error]
    return table


@unittest.skipUnless(os.name == "posix", "the mock CLI needs a shebang")
class ColdStart(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.docs = self.root / "shipped"
        (self.docs / "docs").mkdir(parents=True)
        (self.docs / "llms.txt").write_text(f"# Zams v{VERSION}\n\n> Check for `zams {VERSION}`.\n")
        (self.docs / "docs/cli-help.txt").write_text(
            f"# Zams v{VERSION} Verbatim CLI Help\n\n=== zams --version (exit=0) ===\nzams {VERSION}\n\n"
            "=== zams sim --help (exit=0) ===\nUsage: zams sim\n\nRun a deck.\n")
        self.table = responses()
        self.hook = ""

    def mock(self, python=sys.executable):
        table = {args: [code, out if isinstance(out, str) else json.dumps(out), err]
                 for args, (code, out, err) in self.table.items()}
        path = self.root / "zams"
        path.write_text(MOCK.format(python=python, hook=self.hook, table=json.dumps(table)))
        path.chmod(0o755)
        return path

    def replay(self, source=None, sha=SHA, version=VERSION, **options):
        return cold.replay(source or self.mock(), sha, version,
                           **{"docs_root": self.docs, "isolation": "env", "timeout": 30, **options})

    def status(self, receipt):
        return {item["name"]: item["status"] for item in receipt["checks"]}

    def assert_fails(self, name, message, receipt=None):
        receipt = receipt or self.replay()
        self.assertEqual(receipt["verdict"], "FAIL")
        check, = [item for item in receipt["checks"] if item["name"] == name]
        self.assertEqual(check["status"], "FAIL", receipt["checks"])
        self.assertRegex(check["detail"], message)
        return receipt

    def test_clean_run_and_canonical_receipt(self):
        foreign = dict.fromkeys(("CARGO_HOME", "CARGO_TARGET_DIR", "RUSTFLAGS", "RUSTUP_HOME", "GH_TOKEN",
                                 "GITHUB_TOKEN", "ZAMS_OSDI_DIR", "ZAMS_CACHE_DIR", "LD_PRELOAD"), "")
        with patch.dict(os.environ, foreign):
            receipt = self.replay()
            again = self.replay()
        self.assertEqual(receipt["verdict"], "PASS", receipt["checks"])
        self.assertEqual(tuple(self.status(receipt)), cold.CHECK_NAMES)
        self.assertEqual(receipt["schema"], "zams.cold-start-sandbox/1")
        self.assertEqual((receipt["git_sha"], receipt["version"]), (SHA, VERSION))
        self.assertEqual(receipt["binary"]["sha256"], cold.sha256((self.root / "zams").read_bytes()))
        self.assertEqual(receipt["determinism"]["certificate_sha256"], DIGEST)
        digests = receipt["determinism"]["sha256"]
        self.assertEqual(digests.keys(), cold.SWEEPS.keys())
        for name, pair in digests.items():
            expected = cold.sha256(self.table[key(*cold.SWEEPS[name])][1].encode())
            self.assertEqual(pair, {"1": expected, "4": expected})
        self.assertEqual(receipt["dirty_attestation"], "not_embedded")
        self.assertIs(receipt["isolation"]["network_blocked"], False)
        text = cold.canonical(receipt)
        self.assertEqual(text, cold.canonical(again))
        self.assertEqual(text, json.dumps(json.loads(text), sort_keys=True, separators=(",", ":")) + "\n")
        self.assertNotIn(tempfile.gettempdir() + "/zams-cold-start", text)

    def test_wrong_commit_stops_the_replay(self):
        receipt = self.assert_fails("provenance", "expected git_sha f+", self.replay(sha="f" * 40))
        self.assertEqual(receipt["git_sha"], SHA)
        status = self.status(receipt)
        self.assertEqual({status[name] for name, _ in cold.Replay.CHECKS[1:]}, {"NOT_RUN"})
        for sha in ("", "0" * 40, SHA[:7], SHA.upper(), "g" * 40):
            with self.subTest(sha=sha):
                self.assert_fails("setup", "40-hex", self.replay(sha=sha))

    def test_every_report_carries_the_commit(self):
        self.table[key("pdk", "doctor", "--json")][1]["git_sha"] = "f" * 40
        self.assert_fails("doctor", "expected git_sha")

    def test_wrong_version(self):
        self.assert_fails("provenance", "expected zams 9.8.8", self.replay(version="9.8.8"))

    def test_dirty_markers(self):
        demo = self.table[key("demo", "--json")][1]
        for fields, message in (({"git_sha": SHA + "-dirty"}, "git_sha"), ({"dirty": True}, "dirty build"),
                                ({"git_dirty": "true"}, "dirty build"), ({"git_dirty": None}, "dirty build"),
                                ({"provenance": {"git_dirty": True}}, "dirty build")):
            with self.subTest(fields=fields), patch.dict(demo, fields):
                self.assert_fails("provenance", message)
        self.table[key("--version")][1] = f"zams {VERSION}-dirty\n"
        self.assert_fails("provenance", "expected zams")

    def test_binary_digest_pin(self):
        binary = self.mock()
        digest = cold.sha256(binary.read_bytes())
        self.assertEqual(self.replay(binary, expected_binary_sha256=digest)["verdict"], "PASS")
        self.assert_fails("setup", "expected binary SHA-256", self.replay(binary, expected_binary_sha256=DIGEST))

    def test_stray_files(self):
        # Write on the last command so later mock calls do not see the file first.
        last = 'if args[0] == "sim" and "negative_cap.sp" in args:\n    '
        for name, where in (("home", '$HOME/.zamsrc'), ("config", "$XDG_CONFIG_HOME/zams"),
                            ("cache", "$XDG_CACHE_HOME/zams"), ("tmp", "$TMPDIR/left"), ("work", "core")):
            with self.subTest(name=name):
                self.hook = last + f'open(os.path.expandvars("{where}"), "w").close()'
                receipt = self.assert_fails("sandbox_clean", name)
                self.assertEqual(self.status(receipt)["negative_cap"], "PASS")

    def test_changed_deck(self):
        self.hook = 'if args[0] == "sim" and "negative_cap.sp" in args: open("op.sp", "a").write("*")'
        self.assert_fails("sandbox_clean", "deck changed")

    def test_doctor_paths_outside_the_sandbox(self):
        summary = self.table[key("pdk", "doctor", "--json")][1]["summary"]
        for name in ("osdi_dir", "cache_dir"):
            for path in ("/opt/osdi", "@ROOT@/../osdi", None):
                with self.subTest(name=name, path=path), patch.dict(summary, {name: path}):
                    self.assert_fails("doctor", f"{name} escapes")

    def test_thread_mismatch_in_any_analysis(self):
        for name, args in cold.SWEEPS.items():
            with self.subTest(name=name):
                self.table = responses()
                # Change the last decimal of the last cell.
                row = self.table[key(*args, "--threads", "4")]
                row[1] = row[1][:-2] + ("1" if row[1][-2] != "1" else "2") + "\n"
                receipt = self.assert_fails("threads_1t_4t", f"different 1T and 4T results: {name}$")
                pair = receipt["determinism"]["sha256"][name]
                self.assertNotEqual(pair["1"], pair["4"])

    def test_certificate_must_prove_zero_ulp(self):
        cert = self.table[key("cert", "chain.sp", "--probe", "out", "--thread-set", "1,4", "--json")][1]
        for target, fields in ((cert["summary"], {"max_ulp_diff": 1}), (cert["summary"], {"thread_set": [1]}),
                               (cert["checks"][1], {"status": "FAIL"}), (cert, {"checks": []}),
                               (cert, {"verdict": "VACUOUS"}), (cert["summary"], {"waveform_digest": None})):
            with self.subTest(fields=fields), patch.dict(target, fields):
                self.assert_fails("threads_1t_4t", "certificate")

    def test_floating_gate_leak(self):
        gate = ("sim", "--netlist", "floating_gate.sp", "--probe", "v(in),v(fg),i(VDD)")
        table = self.table
        for args, row, message in (
            (gate, [0, table[key(*gate)][1], ""], "0.0 S charge closure"),
            (gate, [0, table[key(*gate)][1], table[key(*gate)][2].replace("0.0 S", "1e-12 S")], "0.0 S charge"),
            (gate, [0, table[key(*gate)][1].replace("0.75", "0.7499"), table[key(*gate)][2]], "drifted"),
            ((*gate, "--json"), [0, report(resolved_policy={"permanent_shunt_siemens": 1e-18}), ""], "0 S permanent"),
            ((*gate, "--json"), [0, report(resolved_policy=None), ""], "0 S permanent"),
            ((*gate, "--strict-dc-float"), [0, "", ""], "expected exit 4, got 0"),
        ):
            with self.subTest(message=message), patch.dict(table, {key(*args): row}):
                self.assert_fails("floating_gate", message)

    def test_negative_capacitor_must_be_refused(self):
        args = key("negative_cap.sp")
        error = self.table[args][2]
        for row, message in (([0, "", ""], "expected exit 3, got 0"), ([139, "", error], "got 139"),
                             ([3, "", "zams: bad deck\n"], "invalid capacitance"),
                             ([3, "time_s,v(out)\n", error], "still produced")):
            with self.subTest(row=row), patch.dict(self.table, {args: row}):
                self.assert_fails("negative_cap", message)

    def test_wrong_physics(self):
        for name, args in (("op", ("op", "--netlist", "op.sp")),
                           *((name, cold.SWEEPS[name]) for name in ("dc", "ac", "tran", "noise"))):
            header, *rows = self.table[key(*args)][1].splitlines()
            cells = rows[-1].split(",")
            # Column 1 is a result in all but the operating point.
            column = 0 if name == "op" else 1
            cells[column] = repr(float(cells[column]) * 1.01)
            wrong = "\n".join([header, *rows[:-1], ",".join(cells)]) + "\n"
            for text in (wrong, header + "\n", "", wrong.replace(cells[column], "nan")):
                with self.subTest(name=name, text=text[-40:]), patch.dict(self.table, {key(*args): [0, text, ""]}):
                    self.assert_fails(name, ".")

    def test_docs_mismatch(self):
        with patch.dict(self.table, {key("sim", "--help"): [0, "Usage: zams simulate\n", ""]}):
            self.assert_fails("shipped_docs", "zams sim --help differs")
        for name in cold.DOCS:
            path = self.docs / name
            text = path.read_text()
            with self.subTest(name=name):
                path.write_text(text.replace(VERSION, "9.8.6"))
                self.assert_fails("shipped_docs", "does not describe")
                path.unlink()
                self.assert_fails("setup", "FileNotFoundError")
            path.write_text(text)

    def test_crash_and_timeout(self):
        self.hook = 'if args[0] == "op": os.kill(os.getpid(), 11)'
        self.assert_fails("op", "got -11")
        self.hook = 'import time\nif args[0] == "--version": time.sleep(60)'
        self.assert_fails("provenance", "timed out", self.replay(timeout=1))

    def test_malformed_report(self):
        for row in ([0, "{", ""], [0, "[]", ""], [0, {**report(), "schema": "zams.result/2"}, ""],
                    [0, report(code=1), ""]):
            with self.subTest(row=row), patch.dict(self.table, {key("demo", "--json"): row}):
                self.assert_fails("provenance", "demo")

    def test_archives(self):
        binary = self.mock()
        docs = {name: self.docs / name for name in cold.DOCS}

        def pack(name, files):
            path = self.root / name
            if name.endswith(".zip"):
                with zipfile.ZipFile(path, "w") as archive:
                    for target, source in files.items():
                        archive.write(source, target)
            else:
                with tarfile.open(path, "w:gz") as archive:
                    for target, source in files.items():
                        archive.add(source, target)
            return path

        for name in ("zams.tar.gz", "zams.zip"):
            for files, origin in (({"zams": binary}, "supplied"), ({"zams": binary, **docs}, "archive")):
                with self.subTest(name=name, origin=origin):
                    path = pack(name, files)
                    receipt = self.replay(path)
                    self.assertEqual(receipt["verdict"], "PASS", receipt["checks"])
                    self.assertEqual(receipt["docs"]["source"], origin)
                    self.assertEqual(receipt["archive"], {"name": name, "sha256": cold.sha256(path.read_bytes())})
                    self.assertEqual(receipt["binary"]["sha256"], cold.sha256(binary.read_bytes()))
            for files, message in (({"llms.txt": docs["llms.txt"]}, "one zams executable"),
                                   ({"zams": binary, "llms.txt": docs["llms.txt"]}, "only part"),
                                   ({"zams": binary, "../evil": binary}, "unsafe archive member")):
                with self.subTest(name=name, message=message):
                    self.assert_fails("setup", message, self.replay(pack(name, files)))
            (self.root / name).write_bytes(b"truncated")
            self.assert_fails("setup", "unreadable archive", self.replay(self.root / name))
        link = self.root / "link"
        link.symlink_to("/bin/true")
        self.assert_fails("setup", "unsafe archive member", self.replay(pack("link.tar.gz", {"zams": link})))

    def test_sandbox_inside_a_checkout(self):
        # Linked worktrees have a .git file instead of a directory.
        (self.root / ".git").write_text("gitdir: elsewhere\n")
        with patch.object(tempfile, "tempdir", str(self.root)):
            self.assert_fails("setup", "inside the Git checkout")

    def test_namespace_never_falls_back(self):
        with patch.object(shutil, "which", return_value=None):
            receipt = self.assert_fails("setup", "bubblewrap", self.replay(isolation="namespace"))
        self.assertEqual(self.status(receipt)["provenance"], "NOT_RUN")

    def test_namespace_hides_the_host_and_network(self):
        python = Path(sys.executable).resolve()
        bwrap = shutil.which("bwrap")
        if not bwrap or Path("/usr") not in python.parents or subprocess.run(
                [bwrap, "--unshare-all", "--ro-bind", "/", "/", "/usr/bin/true"], capture_output=True).returncode:
            self.skipTest("requires bubblewrap, user namespaces and a Python in /usr")
        self.hook = f"""import socket
if os.path.exists({str(cold.ROOT)!r}) or os.path.exists({str(self.root)!r}) or os.getuid() != 65534:
    sys.exit(96)
if [name for _, name in socket.if_nameindex()] != ["lo"]:
    sys.exit(95)
try:
    open(sys.argv[0], "a")
    sys.exit(94)
except OSError:
    pass"""
        # -S and -I still import socket from the standard library.
        receipt = self.replay(self.mock(python), isolation="namespace")
        self.assertEqual(receipt["verdict"], "PASS", receipt["checks"])
        self.assertIs(receipt["isolation"]["network_blocked"], True)
        self.assertIs(receipt["isolation"]["host_files_hidden"], True)

    def test_command_line(self):
        output = self.root / "receipt.json"
        args = [str(self.mock()), "--expected-version", VERSION, "--docs-root", str(self.docs),
                "--isolation", "env", "--receipt", str(output)]
        for sha, code, verdict in ((SHA, 0, "PASS"), ("f" * 40, 1, "FAIL")):
            with self.subTest(verdict=verdict), contextlib.redirect_stderr(io.StringIO()) as log:
                self.assertEqual(cold.main([*args, "--expected-sha", sha]), code)
                self.assertEqual(json.loads(output.read_bytes())["verdict"], verdict)
                self.assertIn(f"cold-start sandbox: {verdict}", log.getvalue())


@unittest.skipUnless(os.environ.get("ZAMS_BIN"), "set ZAMS_BIN to replay a built CLI")
class BuiltCli(unittest.TestCase):
    def test_built_cli(self):
        sha = os.environ.get("ZAMS_EXPECTED_SHA") or subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=cold.ROOT, text=True).strip()
        version = (cold.ROOT / "VERSION").read_text(encoding="ascii").strip()
        isolation = "namespace" if shutil.which("bwrap") else "env"
        binary = Path(os.environ["ZAMS_BIN"])
        receipt = cold.replay(binary, sha, version, isolation=isolation)
        self.assertEqual(receipt["verdict"], "PASS", receipt["checks"])
        wrong = cold.replay(binary, "f" * 40, version, isolation=isolation)
        self.assertEqual(wrong["verdict"], "FAIL")


if __name__ == "__main__":
    unittest.main()
