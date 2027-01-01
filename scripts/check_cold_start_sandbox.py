#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Replay a Zams release offline from an empty home using only its shipped docs.

Copy the binary (or unpack a release archive) with llms.txt and docs/cli-help.txt
into a new private directory outside every Git checkout. Check the embedded
version and commit, replay the help transcript, then run standalone decks against
closed-form references. Any mismatch, crash, timeout or stray file is a FAIL. The
whole sandbox tree is checked after every command.

The default namespace isolation needs Linux bubblewrap. It hides the host file
system except /usr, removes the network and runs as an unprivileged user. Pass
--isolation env on other hosts. The receipt then says the network and file
system were not enforced. There is no automatic fallback.

Dirty version or commit markers fail. When present, provenance.git_dirty must
be false. Pin the executable from a trusted clean build with --expected-binary-sha256.
Local runs can pass --allow-unpinned-binary instead. An archive must ship both docs
unless --allow-supplied-docs permits the copies in --docs-root. The receipt records
both opt-outs.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import platform
import re
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile
import zipfile


ROOT = Path(__file__).resolve().parents[1]
SCHEMA = "zams.cold-start-sandbox/1"
RESULT_SCHEMA = "zams.result/3"
DOCS = ("llms.txt", "docs/cli-help.txt")
THREADS = ("1", "4")
# These must stay empty. Zams may not need or leave behind any user state.
PRIVATE = ("home", "config", "cache", "data", "tmp")

OP = """Diode-connected NMOS operating point
.model n nmos level=1 vto=0.5 kp=200u
VDD vdd 0 1.8
RD vdd d 10k
M1 d d 0 0 n w=10u l=1u
.op
.end
"""
DC = """Resistive divider sweep
V1 in 0 0
R1 in out 1k
R2 out 0 3k
.dc V1 0 2 0.5
.end
"""
AC = """RC low-pass response
V1 in 0 DC 0 AC 1
R1 in out 1k
C1 out 0 1n
.ac dec 10 1k 10meg
.end
"""
TRAN = """RC step response
V1 in 0 PULSE(0 1 0 1n 1n 1 2)
R1 in out 1k
C1 out 0 1n
.tran 50n 5u
.end
"""
NOISE = """Divider thermal noise
V1 in 0 DC 0 AC 1
R1 in out 1k
R2 out 0 1k
C1 out 0 1n
.noise v(out) V1 dec 5 1k 10meg
.end
"""
CHAIN = """CMOS inverter chain
.model n nmos level=1 vto=0.4 kp=200u
.model p pmos level=1 vto=-0.4 kp=100u
VDD vdd 0 1.2
VIN in 0 PULSE(0 1.2 1n 100p 100p 2n 5n)
MN1 a in 0 0 n w=1u l=0.18u
MP1 a in vdd vdd p w=2u l=0.18u
CA a 0 10f
MN2 out a 0 0 n w=1u l=0.18u
MP2 out a vdd vdd p w=2u l=0.18u
COUT out 0 10f
.tran 10p 10n
.end
"""
# A 1e-12 S shunt would discharge this 4 fF gate in 4 ms. Hold it for 1 s.
FLOATING_GATE = """Insulated NMOS gate behind a capacitive divider
.model n nmos level=1 vto=0.5 kp=200u
VDD d 0 1.2
V1 in 0 PWL(0 0 1u 1 1 1)
C1 in fg 3f
C2 fg 0 1f
M1 d fg 0 0 n w=1u l=1u
.tran 10m 1
.end
"""
NEGATIVE_CAP = """Active capacitor without a positive ground return
V1 in 0 1
R1 in out 1k
C1 out 0 -1p
.tran 10n 1u
.end
"""
DECKS = {"op.sp": OP, "dc.sp": DC, "ac.sp": AC, "tran.sp": TRAN, "noise.sp": NOISE,
         "chain.sp": CHAIN, "floating_gate.sp": FLOATING_GATE, "negative_cap.sp": NEGATIVE_CAP}
# Every deck command whose complete stdout must match between worker counts.
SWEEPS = {
    "dc": ("dc", "--netlist", "dc.sp", "--probe", "v(out)"),
    "ac": ("ac", "--netlist", "ac.sp", "--probe", "v(out)"),
    "noise": ("noise", "--netlist", "noise.sp"),
    "tran": ("sim", "--netlist", "tran.sp", "--probe", "v(out)"),
    "chain": ("sim", "--netlist", "chain.sp", "--probe", "v(a),v(out)"),
}


class CheckError(Exception):
    """A blocking verdict for the current check."""


def require(condition, message):
    if not condition:
        raise CheckError(message)


def near(actual, target, rel, label, absolute=0.0):
    require(math.isclose(actual, target, rel_tol=rel, abs_tol=absolute),
            f"{label}: expected {target!r}, got {actual!r}")


def timeline(times, step, stop):
    """Require a strictly increasing time axis without gaps from the first print step to stop."""
    require(0 <= times[0] <= step * (1 + 1e-9), f"first sample at {times[0]!r} s, expected one by {step!r} s")
    for before, after in zip(times, times[1:]):
        require(after > before, f"time does not increase after {before!r} s")
        require(after - before <= step * (1 + 1e-6), f"no samples between {before!r} s and {after!r} s")
    near(times[-1], stop, 1e-9, "final time")


def decode(data):
    return data.decode("utf-8").replace("\r\n", "\n")


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def canonical(receipt):
    """Sorted keys, no spaces, ASCII escapes and one final newline."""
    return json.dumps(receipt, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"


def table(text, columns):
    """Parse a numeric CSV with an exact header into finite rows."""
    header, *rows = text.splitlines() or [""]
    require(header.split(",") == columns, f"expected columns {columns}, got {header!r}")
    try:
        values = [[float(cell) for cell in row.split(",")] for row in rows]
    except ValueError as exc:
        raise CheckError(f"invalid CSV: {exc}") from exc
    require(values and all(len(row) == len(columns) and all(map(math.isfinite, row)) for row in values),
            "missing, ragged or nonfinite CSV rows")
    return values


def archive_files(path):
    """Read regular files only. Reject links, devices, duplicates and escapes."""
    files = {}

    def add(name, data):
        pure = PurePosixPath(name)
        require(not (pure.is_absolute() or ".." in pure.parts or "\\" in name or ":" in name),
                f"unsafe archive member {name!r}")
        require(str(pure) not in files, f"duplicate archive member {name!r}")
        files[str(pure)] = data

    try:
        if path.name.endswith(".zip"):
            with zipfile.ZipFile(path) as archive:
                for item in archive.infolist():
                    kind = stat.S_IFMT(item.external_attr >> 16)
                    if item.is_dir():
                        continue
                    require(kind in (0, stat.S_IFREG), f"unsafe archive member {item.filename!r}")
                    add(item.filename, archive.read(item))
        else:
            with tarfile.open(path, "r:gz") as archive:
                for item in archive:
                    if item.isdir():
                        continue
                    require(item.isreg(), f"unsafe archive member {item.name!r}")
                    add(item.name, archive.extractfile(item).read())
    except (OSError, EOFError, tarfile.TarError, zipfile.BadZipFile) as exc:
        raise CheckError(f"unreadable archive: {exc}") from exc
    return files


def check_op(text):
    rows = table(text, ["v(d)", "v(vdd)", "i(vdd)"])
    require(len(rows) == 1, f"expected one operating point, got {len(rows)}")
    (drain, rail, supply), = rows
    near(rail, 1.8, 1e-12, "v(vdd)")
    # kp*W/(2L)*(v-vto)^2 = (1.8-v)/RD, with x = v - vto.
    beta, drop = 1e-3 * 1e4, 1.3
    near(drain, 0.5 + (math.sqrt(1 + 4 * beta * drop) - 1) / (2 * beta), 1e-6, "v(d)")
    near(supply, -(1.8 - drain) / 1e4, 1e-6, "i(vdd)")
    return f"v(d) = {drain!r} V"


def check_dc(text):
    rows = table(text, ["source_value", "v(out)"])
    require([row[0] for row in rows] == [0, 0.5, 1, 1.5, 2], "wrong sweep grid")
    for source, out in rows:
        near(out, 0.75 * source, 1e-12, f"v(out) at {source} V", 1e-15)
    return f"{len(rows)} points"


def check_ac(text):
    rows = table(text, ["frequency_hz", "real(v(out))", "imag(v(out))", "magnitude", "phase_deg"])
    require(len(rows) == 41, f"expected 41 frequencies, got {len(rows)}")
    for i, (frequency, real, imag, magnitude, phase) in enumerate(rows):
        near(frequency, 10 ** (3 + i / 10), 1e-9, "frequency")
        ratio = math.tau * frequency * 1e-6
        require(abs(complex(real, imag) - 1 / complex(1, ratio)) < 1e-9, f"wrong phasor at {frequency} Hz")
        near(magnitude, 1 / math.hypot(1, ratio), 1e-9, f"magnitude at {frequency} Hz")
        near(phase, -math.degrees(math.atan(ratio)), 0, f"phase at {frequency} Hz", 1e-6)
    return f"{len(rows)} frequencies"


def check_tran(text):
    rows = table(text, ["time_s", "v(out)"])
    timeline([row[0] for row in rows], 5e-8, 5e-6)
    tau, rise = 1e-6, 1e-9
    for time, out in rows:
        if time > rise:
            expected = 1 - tau / rise * math.expm1(rise / tau) * math.exp(-time / tau)
        else:
            expected = (time + tau * math.expm1(-time / tau)) / rise
        near(out, expected, 0, f"v(out) at {time} s", 1e-3)
    return f"{len(rows)} samples"


def check_noise(text):
    rows = table(text, ["frequency_hz", "output_psd", "input_psd"])
    require(len(rows) == 21, f"expected 21 frequencies, got {len(rows)}")
    thermal = 4 * 1.380649e-23 * 300.15 * 500
    for i, (frequency, output, source) in enumerate(rows):
        near(frequency, 10 ** (3 + i / 5), 1e-9, "frequency")
        rolloff = 1 + (math.tau * frequency * 500e-9) ** 2
        near(output, thermal / rolloff, 1e-5, f"output PSD at {frequency} Hz")
        near(source, 4 * thermal, 1e-5, f"input PSD at {frequency} Hz")
    return f"{len(rows)} frequencies"


def check_chain(text):
    """Require settled rails, and one monotonic ripple through both gates per input edge."""
    rows = table(text, ["time_s", "v(a)", "v(out)"])
    timeline([row[0] for row in rows], 1e-11, 1e-8)
    high, settle = 1.2, 3e-10
    # Start of each input edge and the level it drives. The input is low before the first edge.
    edges = ((0.0, 0.0), (1e-9, high), (3.1e-9, 0.0), (6e-9, high), (8.1e-9, 0.0))
    for i, (start, level) in enumerate(edges):
        end = edges[i + 1][0] if i + 1 < len(edges) else math.inf
        span = [row for row in rows if start <= row[0] < end]
        for time, first, out in span:
            require(-1e-3 <= min(first, out) and max(first, out) <= high + 1e-3, f"beyond the rails at {time} s")
            if i == 0 or time >= start + settle:
                near(first, high - level, 0, f"v(a) at {time} s", 1e-3)
                near(out, level, 0, f"v(out) at {time} s", 1e-3)
        if i:
            sign = 1 if level else -1
            for (_, a0, out0), (time, a1, out1) in zip(span, span[1:]):
                require(sign * (a1 - a0) <= 1e-6 and sign * (out1 - out0) >= -1e-6,
                        f"non-monotonic edge at {time} s")
            first = next(time for time, a, _ in span if (a < high / 2) == bool(level))
            second = next(time for time, _, out in span if (out > high / 2) == bool(level))
            require(start < first < second, f"v(out) does not follow v(a) after {start} s")
    return f"{len(rows)} samples"


# One validator per SWEEPS entry.
VALIDATE = {"dc": check_dc, "ac": check_ac, "noise": check_noise, "tran": check_tran, "chain": check_chain}


class Sandbox:
    def __init__(self, root, isolation, timeout):
        self.root = root.resolve()
        # A linked worktree has a .git file, so test for existence only.
        for parent in (self.root, *self.root.parents):
            require(not (parent / ".git").exists(), f"sandbox lies inside the Git checkout {parent}")
        for name in ("bin", "docs", "work", *PRIVATE):
            (self.root / name).mkdir(mode=0o700)
        self.work = self.root / "work"
        self.isolation = isolation
        self.timeout = timeout
        self.binary = None
        self.contamination = None
        # Build from nothing. Inherited CARGO_*, RUST*, ZAMS_*, LD_* and tokens never enter.
        path = {name: str(self.root / name) for name in ("bin", *PRIVATE)}
        self.env = {
            "HOME": path["home"], "USERPROFILE": path["home"],
            "XDG_CONFIG_HOME": path["config"], "XDG_CACHE_HOME": path["cache"],
            "XDG_DATA_HOME": path["data"], "LOCALAPPDATA": path["data"],
            "TMPDIR": path["tmp"], "TMP": path["tmp"], "TEMP": path["tmp"],
            "PATH": path["bin"], "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8",
        }
        if os.name == "nt":
            self.env["SYSTEMROOT"] = os.environ["SYSTEMROOT"]
        self.prefix = self.namespace() if isolation == "namespace" else []

    def namespace(self):
        bwrap = shutil.which("bwrap")
        require(sys.platform == "linux" and bwrap,
                "namespace isolation needs Linux bubblewrap (bwrap). "
                "Use --isolation env to run without network and file system isolation")
        command = [bwrap, "--unshare-all", "--uid", "65534", "--gid", "65534", "--cap-drop", "ALL",
                   "--die-with-parent", "--new-session", "--clearenv", "--ro-bind", "/usr", "/usr"]
        for name in ("lib", "lib64"):
            host = Path("/", name)
            if host.is_symlink():
                command += ["--symlink", os.readlink(host), str(host)]
            elif host.exists():
                command += ["--ro-bind", str(host), str(host)]
        command += ["--ro-bind-try", "/etc/ld.so.cache", "/etc/ld.so.cache",
                    "--proc", "/proc", "--dev", "/dev", "--bind", str(self.root), str(self.root)]
        for name in ("bin", "docs"):
            command += ["--ro-bind", str(self.root / name), str(self.root / name)]
        for name, value in self.env.items():
            command += ["--setenv", name, value]
        return [*command, "--chdir", str(self.work), "--"]

    def install(self, files):
        """Write the binary and docs. The checkout is not used after this point."""
        for name, data in files.items():
            path = self.root / name
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(data)
            path.chmod(0o500 if name.startswith("bin/") else 0o400)
        self.binary, = (self.root / name for name in files if name.startswith("bin/"))
        for name, deck in DECKS.items():
            (self.work / name).write_bytes(deck.encode("ascii"))
        self.installed = self.snapshot()

    def snapshot(self):
        """Map every path below the root, and the root itself, to its mode and content."""
        found = {".": (self.root.lstat().st_mode, None)}

        def scan(directory):
            for entry in os.scandir(directory):
                path = Path(entry.path)
                mode = path.lstat().st_mode
                content = None
                if stat.S_ISREG(mode):
                    content = sha256(path.read_bytes())
                elif stat.S_ISLNK(mode):
                    content = os.readlink(path)
                found[path.relative_to(self.root).as_posix()] = (mode, content)
                if stat.S_ISDIR(mode):
                    scan(path)

        scan(self.root)
        return found

    def scrub(self, text):
        return text.replace(str(self.root), "$SANDBOX")

    def run_raw(self, *args, code=0):
        """Run one command, check the whole tree, then return its exact stdout and stderr bytes."""
        command = [*self.prefix, str(self.binary), *args]
        label = "zams " + " ".join(args)
        try:
            done = subprocess.run(command, cwd=self.work, env=self.env, stdin=subprocess.DEVNULL,
                                  capture_output=True, timeout=self.timeout)
        except subprocess.TimeoutExpired as exc:
            raise CheckError(f"{label}: timed out after {self.timeout} s") from exc
        except OSError as exc:
            raise CheckError(f"{label}: {exc}") from exc
        finally:
            # Crashes and timeouts must not leave files either.
            self.check_clean(label)
        # bwrap reports a signal as 128+N. Neither form matches a documented exit.
        require(done.returncode == code,
                f"{label}: expected exit {code}, got {done.returncode}: "
                f"{(done.stderr or done.stdout).decode('utf-8', 'replace')[:600]}")
        return done.stdout, done.stderr

    def run(self, *args, code=0):
        return tuple(map(decode, self.run_raw(*args, code=code)))

    def check_clean(self, label):
        """Fail on any change. Remember the first one in case a later command removes it."""
        try:
            found = self.snapshot()
            changed = sorted(name for name in found.keys() | self.installed.keys()
                             if found.get(name) != self.installed.get(name))
            problem = f"stray, missing or changed sandbox paths {changed[:10]}" if changed else None
        except OSError as exc:
            problem = f"unreadable sandbox: {exc}"
        if problem:
            self.contamination = self.contamination or f"{label}: {problem}"
            raise CheckError(f"{label}: {problem}")

    def final_clean(self):
        require(self.contamination is None, self.contamination)
        self.check_clean("after the last command")
        return "no stray or changed files after any command"


class Replay:
    def __init__(self, sandbox, expected_sha, expected_version):
        self.sandbox = sandbox
        self.run = sandbox.run
        self.expected_sha = expected_sha
        self.expected_version = expected_version
        self.version = self.git_sha = None
        self.dirty_attestation = "not_embedded"
        self.digests = {}
        self.certificate = None

    def report(self, *args, code=0):
        """Every JSON report must carry the expected, unmarked build identity."""
        stdout, stderr = self.run(*args, "--json", code=code)
        try:
            report = json.loads(stdout)
        except ValueError as exc:
            raise CheckError(f"{args[0]}: invalid JSON: {exc}") from exc
        require(isinstance(report, dict) and report.get("schema") == RESULT_SCHEMA,
                f"{args[0]}: expected {RESULT_SCHEMA}")
        self.git_sha = report.get("git_sha")
        require(self.git_sha == self.expected_sha,
                f"{args[0]}: expected git_sha {self.expected_sha}, got {self.git_sha!r}")
        require(report.get("zams_version") == self.expected_version,
                f"{args[0]}: expected zams_version {self.expected_version}, got {report.get('zams_version')!r}")
        provenance = report.get("provenance") or {}
        if "git_dirty" in provenance:
            dirty = provenance["git_dirty"]
            self.dirty_attestation = "clean" if dirty is False else "dirty" if dirty is True else "unknown"
        for fields in (report, provenance):
            for key in ("dirty", "git_dirty"):
                require(fields.get(key, False) is False, f"{args[0]}: dirty build ({key}={fields.get(key)!r})")
        require(report.get("exit_code") == code, f"{args[0]}: JSON and process exits differ")
        return report, stderr

    def provenance(self):
        stdout, _ = self.run("--version")
        match = re.fullmatch(r"zams (\S+)\n", stdout)
        self.version = match[1] if match else None
        require(self.version == self.expected_version,
                f"expected zams {self.expected_version}, got {stdout[:200]!r}")
        self.report("demo")
        return f"zams {self.version} at {self.git_sha}"

    def shipped_docs(self):
        llms, transcript = (decode((self.sandbox.root / "docs" / Path(name).name).read_bytes())
                            for name in DOCS)
        version = self.expected_version
        require(llms.startswith(f"# Zams v{version}\n") and f"`zams {version}`" in llms,
                f"llms.txt does not describe zams {version}")
        require(transcript.startswith(f"# Zams v{version} "), f"cli-help.txt does not describe zams {version}")
        topics = re.findall(r"^=== zams (.*?) \(exit=(\d+)\) ===\n(.*?)(?=\n=== zams |\Z)",
                            transcript, re.M | re.S)
        require(topics and len(topics) == len(re.findall(r"^=== ", transcript, re.M)),
                "cli-help.txt has no complete command sections")
        for args, code, expected in topics:
            stdout, _ = self.run(*args.split(), code=int(code))
            require(stdout.rstrip("\n") == expected.rstrip("\n"), f"zams {args} differs from cli-help.txt")
        return f"{len(topics)} help topics match"

    def doctor(self):
        report, _ = self.report("pdk", "doctor")
        summary = report.get("summary")
        require(isinstance(summary, dict) and summary.get("ok") is False
                and summary.get("error") == "no OSDI engines installed",
                f"unexpected empty-home report: {summary!r}"[:600])
        for key in ("osdi_dir", "cache_dir"):
            path = summary.get(key)
            require(isinstance(path, str) and self.sandbox.root in Path(path).resolve().parents,
                    f"{key} escapes the sandbox: {path!r}")
        return "no engines, all paths inside the sandbox"

    def demo(self):
        report, _ = self.report("demo")
        values = {}
        for run in report.get("runs") or []:
            values.update(run.get("measurements") or {})
        for name, target in (("divider_v", 1.0), ("rc_at_1us_v", 1 - math.exp(-1)),
                             ("rc_final_v", 1 - math.exp(-5))):
            require(isinstance(values.get(name), (int, float)), f"missing {name}")
            near(values[name], target, 1e-3, name)
        self.run("demo")
        return f"divider_v = {values['divider_v']!r} V"

    def op(self):
        return check_op(self.run("op", "--netlist", "op.sp")[0])

    def sweep(self, name):
        return VALIDATE[name](self.run(*SWEEPS[name])[0])

    def threads(self):
        failed, outputs = [], {}
        for name, args in SWEEPS.items():
            # Compare the exact bytes. Line-ending differences count too.
            outputs[name] = {n: self.sandbox.run_raw(*args, "--threads", n)[0] for n in THREADS}
            self.digests[name] = {n: sha256(data) for n, data in outputs[name].items()}
            if outputs[name]["1"] != outputs[name]["4"]:
                failed.append(name)
        require(not failed, f"different 1T and 4T results: {', '.join(failed)}")
        # Equal garbage is still garbage.
        for name, pair in outputs.items():
            for n, data in pair.items():
                try:
                    VALIDATE[name](decode(data))
                except CheckError as exc:
                    raise CheckError(f"{name} with {n} threads: {exc}") from exc
        # CSV has round-trip precision. The certificate also compares raw binary64 words.
        report, _ = self.report("cert", "chain.sp", "--probe", "out", "--thread-set", ",".join(THREADS))
        summary = report.get("summary") or {}
        checks = {c.get("name"): (c.get("status"), c.get("value")) for c in report.get("checks") or []}
        require(report.get("status") == "PASS" and report.get("verdict") == "PASS"
                and summary.get("thread_set") == [1, 4] and summary.get("max_ulp_diff") == 0
                and checks == {"D0StrictZeroUlp": ("PASS", 0), "D1SameBinaryCrossThread": ("PASS", 0)},
                f"no 0 ULP certificate: {checks}")
        digest = summary.get("waveform_digest")
        require(isinstance(digest, str) and re.fullmatch("[0-9a-f]{64}", digest), "missing certificate digest")
        self.certificate = digest
        return f"{len(SWEEPS)} results and the chain certificate are correct and agree at 0 ULP"

    def floating_gate(self):
        args = ("sim", "--netlist", "floating_gate.sp", "--probe", "v(in),v(fg),i(VDD)")
        # Without this control, a hidden conductive path could pass unnoticed.
        _, refused = self.run(*args, "--strict-dc-float", code=4)
        require("no DC path to ground at fg" in refused, f"wrong strict diagnostic: {refused[:400]}")
        stdout, note = self.run(*args)
        require("passive charge closure at fg" in note and "artificial shunt 0.0 S)" in note,
                f"missing 0.0 S charge closure note: {note[:400]!r}")
        report, _ = self.report(*args)
        shunt = (report.get("resolved_policy") or {}).get("permanent_shunt_siemens")
        require(type(shunt) in (int, float) and shunt == 0, f"expected a 0 S permanent shunt, got {shunt!r}")
        rows = table(stdout, ["time_s", "v(in)", "v(fg)", "i(vdd)"])
        timeline([row[0] for row in rows], 1e-2, 1)
        residual = max(abs(3e-15 * (gate - source) + 1e-15 * gate) for _, source, gate, _ in rows)
        require(residual < 1e-24, f"gate charge drifted by {residual!r} C")
        for _, source, _, drain in rows:
            near(source, 1, 1e-12, "v(in)")
            near(drain, -0.5 * 200e-6 * 0.25 ** 2, 1e-5, "i(vdd)")
        return f"1 s hold, 0.0 S shunt, charge residual {residual!r} C"

    def negative_cap(self):
        for args in (("negative_cap.sp",), ("sim", "--netlist", "negative_cap.sp", "--probe", "v(out)")):
            stdout, stderr = self.run(*args, code=3)
            require(not stdout, "a rejected deck still produced results")
            for detail in ("invalid capacitance: c1", "not positive semidefinite at node out"):
                require(detail in stderr, f"missing {detail!r}: {stderr[:400]}")
        return "rejected with exit 3"

    CHECKS = (
        ("provenance", provenance), ("shipped_docs", shipped_docs), ("doctor", doctor), ("demo", demo),
        ("op", op), *((name, lambda self, name=name: self.sweep(name)) for name in ("dc", "ac", "tran", "noise")),
        ("threads_1t_4t", threads), ("floating_gate", floating_gate), ("negative_cap", negative_cap),
    )


CHECK_NAMES = ("setup", *(name for name, _ in Replay.CHECKS), "sandbox_clean")


def load(source, docs_root, allow_supplied_docs):
    """Return the files to install and a receipt fragment describing their origin."""
    data = source.read_bytes()
    bundle = None
    shipped = {}
    name, binary = source.name, data
    if source.name.endswith((".tar.gz", ".tgz", ".zip")):
        bundle = {"name": source.name, "sha256": sha256(data)}
        members = archive_files(source)
        names = [n for n in ("zams", "zams.exe") if n in members]
        require(len(names) == 1, "expected one zams executable at the archive root")
        name, binary = names[0], members[names[0]]
        shipped = {n: members[n] for n in DOCS if n in members}
        require(len(shipped) in (0, len(DOCS)), f"the archive ships only part of {DOCS}")
        require(shipped or allow_supplied_docs,
                f"the archive does not ship {' and '.join(DOCS)}. "
                "Use --allow-supplied-docs to read them from --docs-root")
    target = "zams.exe" if name.lower().endswith(".exe") else "zams"
    docs = shipped or {n: (docs_root / n).read_bytes() for n in DOCS}
    files = {f"bin/{target}": binary, **{f"docs/{Path(n).name}": body for n, body in docs.items()}}
    return files, {
        "archive": bundle,
        "binary": {"bytes": len(binary), "sha256": sha256(binary)},
        "docs": {"source": "archive" if shipped else "supplied",
                 "sha256": {n: sha256(body) for n, body in docs.items()}},
    }


def replay(source, expected_sha, expected_version, *, docs_root=ROOT, isolation="namespace",
           expected_binary_sha256=None, allow_unpinned_binary=False, allow_supplied_docs=False,
           timeout=60):
    """Run every check and return the receipt. Only its verdict of PASS is success."""
    checks = {name: {"name": name, "status": "NOT_RUN", "detail": None} for name in CHECK_NAMES}
    enforced = isolation == "namespace"
    receipt = {
        "schema": SCHEMA, "verdict": "FAIL", "version": None, "git_sha": None,
        "expected": {"version": expected_version, "git_sha": expected_sha,
                     "binary_sha256": expected_binary_sha256},
        "opt_outs": {"allow_unpinned_binary": allow_unpinned_binary,
                     "allow_supplied_docs": allow_supplied_docs},
        "archive": None, "binary": None, "docs": None,
        # Older releases omit provenance.git_dirty.
        "dirty_attestation": "not_embedded",
        "host": {"system": platform.system(), "machine": platform.machine()},
        "isolation": {"mode": isolation, "network_blocked": enforced, "host_files_hidden": enforced,
                      "environment": []},
        "determinism": {"threads": [int(n) for n in THREADS], "sha256": {},
                        "certificate_sha256": None},
        "checks": list(checks.values()),
    }

    with tempfile.TemporaryDirectory(prefix="zams-cold-start-") as tmp:
        root = Path(tmp).resolve()

        def check(name, action):
            try:
                checks[name].update(status="PASS", detail=action())
                return True
            # Malformed reports can fail in many shapes. All of them block.
            except Exception as exc:
                text = str(exc) if isinstance(exc, CheckError) else f"{type(exc).__name__}: {exc}"
                checks[name].update(status="FAIL", detail=text.replace(str(root), "$SANDBOX"))
                return False

        sandbox = None

        def setup():
            nonlocal sandbox
            require(re.fullmatch(r"[0-9a-f]{40}", expected_sha) and expected_sha != "0" * 40,
                    "expected a nonzero lowercase 40-hex commit SHA")
            files, origin = load(source, docs_root, allow_supplied_docs)
            receipt.update(origin)
            actual = origin["binary"]["sha256"]
            require(expected_binary_sha256 is not None or allow_unpinned_binary,
                    "no trusted binary SHA-256. Use --expected-binary-sha256, "
                    "or --allow-unpinned-binary for a local run")
            require(expected_binary_sha256 in (None, actual),
                    f"expected binary SHA-256 {expected_binary_sha256}, got {actual}")
            box = Sandbox(root, isolation, timeout)
            receipt["isolation"]["environment"] = sorted(box.env)
            box.install(files)
            sandbox = box
            return "private directory outside every checkout"

        if check("setup", setup):
            run = Replay(sandbox, expected_sha, expected_version)
            # A binary of unknown origin cannot provide evidence for the rest.
            if check("provenance", run.provenance):
                for name, action in Replay.CHECKS[1:]:
                    check(name, lambda: action(run))
            check("sandbox_clean", sandbox.final_clean)
            receipt["version"], receipt["git_sha"] = run.version, run.git_sha
            receipt["dirty_attestation"] = run.dirty_attestation
            receipt["determinism"].update(sha256=run.digests, certificate_sha256=run.certificate)
    if all(item["status"] == "PASS" for item in checks.values()):
        receipt["verdict"] = "PASS"
    return receipt


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("source", type=Path, help="zams executable or release .tar.gz/.zip archive")
    parser.add_argument("--expected-sha", required=True, help="exact Git commit used to build the CLI")
    parser.add_argument("--expected-version", help="default: the VERSION file beside this script's checkout")
    parser.add_argument("--expected-binary-sha256", help="SHA-256 of the executable from a trusted clean build")
    parser.add_argument("--allow-unpinned-binary", action="store_true",
                        help="accept a binary without a trusted SHA-256 (recorded in the receipt)")
    parser.add_argument("--allow-supplied-docs", action="store_true",
                        help="accept an archive without docs and use --docs-root (recorded in the receipt)")
    parser.add_argument("--docs-root", type=Path, default=ROOT,
                        help="directory with llms.txt and docs/cli-help.txt for a bare executable")
    parser.add_argument("--isolation", choices=("namespace", "env"), default="namespace")
    parser.add_argument("--timeout", type=float, default=60, help="seconds per command (default 60)")
    parser.add_argument("--receipt", type=Path, help="write the JSON here instead of stdout")
    args = parser.parse_args(argv)
    version = args.expected_version or (ROOT / "VERSION").read_text(encoding="ascii").strip()
    receipt = replay(args.source, args.expected_sha, version, docs_root=args.docs_root,
                     isolation=args.isolation, expected_binary_sha256=args.expected_binary_sha256,
                     allow_unpinned_binary=args.allow_unpinned_binary,
                     allow_supplied_docs=args.allow_supplied_docs, timeout=args.timeout)
    text = canonical(receipt)
    if args.receipt:
        args.receipt.write_bytes(text.encode("ascii"))
    else:
        sys.stdout.write(text)
    for item in receipt["checks"]:
        print(f"{item['status']:<7} {item['name']}: {item['detail']}", file=sys.stderr)
    print(f"cold-start sandbox: {receipt['verdict']}", file=sys.stderr)
    return 0 if receipt["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
