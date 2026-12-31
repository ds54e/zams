#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Local open-PDK replay. No scoreboard authorizes a Rev. 3 claim.

Use --freeze DRAFT --corpus-root DIR --out manifest.frozen.json for the
ngspice-only gate. See replay_manifest.py for draft and quarantine fields.
Use --manifest FROZEN --corpus-root DIR --zams BIN --out FILE for replay.
Keep FILE and its adjacent private raw directory together for verify_replay.py.
Use --ab-ba --binary-a A --binary-b B with --frozen FILE --corpus-root DIR
for full-corpus timing, or omit both inputs for a canary-only control.
Exit 0 for success, 1 for an adverse or inconclusive result, 2 for bad inputs.
"""

import argparse
import json
import math
import os
from pathlib import Path
import re
import shutil
import signal
import socket
import statistics
import struct
import subprocess
import sys
import tempfile
import time

if __package__:
    from . import replay_manifest as inputs
else:
    import replay_manifest as inputs


THREADS = (1, 4, 8)
VERDICTS = ("FAIL", "INCOMPLETE", "MULTISTABLE", "VACUOUS", "UNKNOWN", "PASS")
CANARY = """* Isolated storage with an unloaded 1 V conductance witness
Chold hold 0 1p ic=1.8
.ic v(hold)=1.8
Vwatch watch 0 1
.tran 10u 1m 0 10u uic
.end
"""


def canary(injected=False):
    text = CANARY
    if injected:
        text = text.replace(".tran", "Rleak watch 0 1e15\nRhold hold 0 1e15\n.tran")
    spec = dict(id="injected_1fs" if injected else "high_z", path="hold.sp", command="sim",
                points=101, start=0, stop=1e-3, canary=True, sha256=inputs.sha256(text.encode()))
    return inputs.Deck(spec, {Path(spec["path"]): text.encode()}, None)


def worst(states):
    return min(states, key=VERDICTS.index, default="VACUOUS")


def cli_verdict(doc, code):
    """COMPLETED is provisional until the binary grid and replay checks pass."""
    if code == 1:
        return "FAIL"
    if (doc["schema"] not in ("zams.result/2", "zams.result/3") or type(doc["exit_code"]) is not int
            or doc["exit_code"] != code or not isinstance(doc["checks"], list)
            or not isinstance(doc["summary"], dict)):
        return "INCOMPLETE"
    states = [doc["status"]] + [check["status"] for check in doc["checks"]]
    if "distinct_ops" in doc["summary"]:
        count = doc["summary"]["distinct_ops"]
        if count > 1:
            states.append("MULTISTABLE")
        elif count != 1:
            states.append("UNKNOWN")
    if code == 5:
        states.append("UNKNOWN")
    elif code:
        states.append("INCOMPLETE")
    aliases = {"INCONCLUSIVE": "UNKNOWN", "UNEXERCISED": "VACUOUS",
               "PARTIAL": "INCOMPLETE", "ERROR": "INCOMPLETE"}
    if states[0] == "COMPLETED":
        states[0] = "PASS"
    return worst(s if s in VERDICTS else aliases.get(s, "UNKNOWN") for s in states)


def read_grid(spec, raw):
    """Validate every binary64 word, including the imaginary components."""
    header, marker, data = raw.partition(b"\nBinary:\n")
    fields, variables = header.decode().split("\nVariables:\n")
    info = inputs.unique_keys(line.split(": ", 1) for line in fields.splitlines())
    labels = []
    for line in variables.splitlines():
        index, name, _unit = line.split()
        if int(index) != len(labels) or name in labels:
            raise ValueError("invalid RAW variable list")
        labels.append(name)
    command = spec["command"]
    points = spec.get("points", 1)
    complex_ac = command == "ac"
    width = len(labels) * (2 if complex_ac else 1)
    if (not marker or info["Flags"] != ("complex" if complex_ac else "real")
            or len(labels) != int(info["No. Variables"]) or len(labels) < (1 if command == "op" else 2)
            or int(info["No. Points"]) != points or len(data) != 8 * width * points):
        raise ValueError("missing, truncated or unexpected RAW grid")
    rows = list(struct.iter_unpack(f"<{width}d", data))
    axis = {"sim": "time", "dc": "v(v-sweep)"}.get(command, "frequency")
    for i, row in enumerate(rows):
        if not all(map(math.isfinite, row)):
            raise ValueError("nonfinite RAW sample")
        if command != "op":
            expected = spec["start"] + (spec["stop"] - spec["start"]) * i / (points - 1)
            if (labels[0] != axis or not math.isclose(row[0], expected, rel_tol=1e-12, abs_tol=1e-20)
                    or (complex_ac and row[1] != 0)):
                raise ValueError("invalid RAW axis")
    if complex_ac:
        rows = [tuple(zip(row[::2], row[1::2])) for row in rows]
    return dict(zip(labels, zip(*rows), strict=True))


def check_grid(spec, grid, run):
    if spec.get("canary"):
        hold = grid["v(hold)"]
        # The witness measures |I| / 1 V independently of the 3 mV drift budget.
        shunt = max(map(abs, grid["i(vwatch)"]))
        run.update(initial_v=hold[0], final_v=hold[-1], droop_v=1.8 - min(hold),
                   max_abs_drift_v=max(abs(v - 1.8) for v in hold), permanent_shunt_s=shunt)
        if (any(v != 1.0 for v in grid["v(watch)"]) or hold[0] != 1.8
                or min(hold) < 1.797 or max(hold) > 1.803 or shunt != 0.0):
            return "FAIL"
    elif spec["command"] == "noise":
        if min(grid["onoise_spectrum"] + grid["inoise_spectrum"]) <= 0:
            return "FAIL"
    elif spec["command"] == "op":
        if "probe" in spec and spec["probe"] not in grid:
            return "INCOMPLETE"
    elif len(set(grid[spec.get("probe", "v(out)")])) < 2:
        return "VACUOUS"
    return "PASS"


def verify_output(spec, run, capture, raw, profile):
    if run["exit_code"] == 1:
        return "FAIL"
    doc = inputs.loads(capture["stdout"])
    verdict = cli_verdict(doc, run["exit_code"])
    if verdict != "PASS":
        return verdict
    workers = doc["provenance"]["threads"]
    if doc["command"] != spec["command"] or type(workers) is not int or workers != run["threads"]:
        return "INCOMPLETE"
    if not doc["runs"]:
        return "VACUOUS"
    analysis = "tran" if spec["command"] == "sim" else spec["command"]
    if (doc["truncated"] is not False or doc["total_rows"] != 1 or len(doc["runs"]) != 1
            or doc["runs"][0]["analysis"] != analysis):
        return "INCOMPLETE"
    artifact, = doc["artifacts"]
    if (artifact["format"] != "raw" or artifact["complete"] is not True
            or artifact["bytes"] != len(raw) or artifact["sha256"] != run["raw_sha256"]):
        return "INCOMPLETE"
    grid = read_grid(spec, raw)
    if profile and analysis == "tran":
        matches = re.findall(r"^sim threads=(\d+) .* trajectory_hash=([0-9a-f]{16})$",
                             capture["stderr"], re.M)
        if len(matches) != 1 or int(matches[0][0]) != workers:
            return "INCOMPLETE"
        run["solver_trajectory_hash"] = matches[0][1]
    return check_grid(spec, grid, run)


def grade_run(spec, threads, capture, raw, profile=True):
    inputs.keys(capture, {"exit_code", "stdout", "stderr"})
    code = capture["exit_code"]
    inputs.require(code is None or type(code) is int)
    inputs.require(all(isinstance(capture[key], str) for key in ("stdout", "stderr")))
    run = dict(threads=threads, exit_code=code, capture_sha256=inputs.digest(capture),
               raw_sha256=inputs.sha256(raw))
    try:
        run["verdict"] = verify_output(spec, run, capture, raw, profile)
    except (ValueError, KeyError, TypeError, IndexError, OverflowError, struct.error):
        run["verdict"] = "INCOMPLETE"
    return run


def grade_deck(spec, runs):
    verdict = worst(r["verdict"] for r in runs)
    if tuple(r["threads"] for r in runs) != THREADS:
        verdict = worst([verdict, "INCOMPLETE"])
    if verdict == "PASS":
        hashes = {(r["raw_sha256"], r.get("solver_trajectory_hash")) for r in runs}
        if len(hashes) != 1:
            verdict = "FAIL"
    return dict(id=spec["id"], runs=runs, verdict=verdict, max_ulp=0 if verdict == "PASS" else None)


def summary(decks):
    inputs.require(decks, "zero evaluated decks")
    states = [d["verdict"] for d in decks]
    return {"decks": decks, "verdict": worst(states), "total": len(decks),
            "passed": states.count("PASS"), "verdict_counts": {v: states.count(v) for v in VERDICTS}}


def timed_out(signum, frame):
    raise TimeoutError("Zams exceeded 60 seconds")


def timed_child(argv, cwd, env, timing):
    # Reap only this PID. RUSAGE_CHILDREN would retain earlier peaks.
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        previous = signal.signal(signal.SIGALRM, timed_out)
        try:
            start = time.perf_counter_ns()
            with subprocess.Popen(argv, cwd=cwd, env=env, stdout=out, stderr=err) as child:
                try:
                    signal.alarm(60)
                    _, status, usage = os.wait4(child.pid, 0)
                    end = time.perf_counter_ns()
                except TimeoutError:
                    child.kill()
                    raise
                finally:
                    signal.alarm(0)
                child.returncode = os.waitstatus_to_exitcode(status)
                timing.update(wall_ns=end - start,
                              peak_rss_kib=usage.ru_maxrss // (1024 if sys.platform == "darwin" else 1))
        finally:
            signal.signal(signal.SIGALRM, previous)
        out.seek(0)
        err.seek(0)
        return subprocess.CompletedProcess(argv, child.returncode, out.read(), err.read())


def simulate(binary, deck, threads, timing):
    with tempfile.TemporaryDirectory() as tmp:
        cwd = Path(tmp) / "empty"
        cwd.mkdir()
        staging = Path(tmp) / "corpus"
        netlist = deck.stage(staging)
        argv = [binary, deck.spec["command"], "--netlist", netlist, "--threads", str(threads),
                "--json", "--raw-out", "trace.raw"]
        env = inputs.environment(cwd, threads)
        try:
            if timing is None:
                if deck.spec["command"] == "sim":
                    argv.append("--profile")
                child = subprocess.run(argv, cwd=cwd, env=env, capture_output=True, timeout=60)
            else:
                child = timed_child(argv, cwd, env, timing)
        except (OSError, subprocess.TimeoutExpired):
            return dict(exit_code=None, stdout="", stderr="child unavailable or timed out"), b""
        raw = cwd / "trace.raw"
        def scrub(data):
            for root in (staging, deck.root):
                if root:
                    data = data.replace(os.fsencode(root), b"$CORPUS")
            return data.decode(errors="replace")
        capture = dict(exit_code=child.returncode, stdout=scrub(child.stdout), stderr=scrub(child.stderr))
        return capture, raw.read_bytes() if raw.is_file() and not raw.is_symlink() else b""


def replay(binary, decks, raw_dir=None, profile=True):
    results = []
    for i, deck in enumerate(decks):
        runs = []
        for threads in THREADS:
            timing = {} if not profile else None
            capture, raw = simulate(binary, deck, threads, timing)
            if raw_dir:
                inputs.publish(raw_dir / f"{i}.{threads}.json", capture)
                (raw_dir / f"{i}.{threads}.raw").write_bytes(raw)
            run = grade_run(deck.spec, threads, capture, raw, profile)
            if timing:
                run.update(timing)
            runs.append(run)
        results.append(grade_deck(deck.spec, runs))
    return summary(results)


def benchmark_plan(pairs):
    inputs.require(pairs >= 5, "at least 5 pairs required")
    return {
        "pairs": pairs,
        "order": ["AA"] * pairs + ["AB" if i % 2 == 0 else "BA" for i in range(pairs)],
        "leg": "full corpus at all thread counts, unprofiled",
        "metrics": {"wall_ns": "sum of child wall times", "peak_rss_kib": "max child peak"},
        "rule": "B minus A, unanimous nonzero sign and |median| > max |paired A/A delta|",
        "priority": ["FAIL", "REGRESSION", "INCONCLUSIVE", "IMPROVEMENT"],
    }


def measure_leg(label, binary, decks):
    result = replay(binary, decks, profile=False)
    runs = [r for d in result["decks"] for r in d["runs"]]
    result["binary"] = label
    if runs and all(r.get("wall_ns", 0) > 0 and r.get("peak_rss_kib", 0) > 0 for r in runs):
        result["wall_ns"] = sum(r["wall_ns"] for r in runs)
        result["peak_rss_kib"] = max(r["peak_rss_kib"] for r in runs)
    else:
        result["verdict"] = worst([result["verdict"], "INCOMPLETE"])
    return result


def score_metric(pairs, metric, *, same_binary=False):
    control, deltas = [], []
    for pair in pairs:
        left, right = pair["legs"]
        if left["verdict"] != "PASS" or right["verdict"] != "PASS":
            return {"classification": "FAIL", "normal_classification": "FAIL"}
        if pair["order"] == "BA":
            left, right = right, left
        target = control if pair["order"] == "AA" else deltas
        target.append(right[metric] - left[metric])
    inputs.require(len(deltas) == len(control) >= 5)
    # Keep the control independent of the comparisons, even for identical
    # binaries. Report any signal the normal rule would have produced.
    median = statistics.median(deltas)
    noise = max(map(abs, control))
    unanimous = all(x > 0 for x in deltas) or all(x < 0 for x in deltas)
    classification = "INCONCLUSIVE"
    if unanimous and abs(median) > noise:
        classification = "IMPROVEMENT" if median < 0 else "REGRESSION"
    return {"classification": "INCONCLUSIVE" if same_binary else classification,
            "normal_classification": classification, "paired_deltas": deltas, "median_delta": median,
            "aa_deltas": control, "max_aa_spread": noise, "unanimous_sign": unanimous,
            "exceeds_noise": abs(median) > noise}


def binary_hashes(binaries):
    return dict(binary_a_sha256=inputs.file_sha256(binaries["A"]),
                binary_b_sha256=inputs.file_sha256(binaries["B"]))


def benchmark(binaries, plan, decks, *, identity=None):
    if identity is None:
        identity = binary_hashes(binaries)
    same_binary = identity["binary_a_sha256"] == identity["binary_b_sha256"]
    pairs = []
    baseline = None
    for order in plan["order"]:
        legs = []
        for label in order:
            leg = measure_leg(label, binaries[label], decks)
            if leg["verdict"] == "PASS":
                hashes = [d["runs"][0]["raw_sha256"] for d in leg["decks"]]
                if baseline is None:
                    baseline = hashes
                elif hashes != baseline:
                    leg.update(verdict="FAIL", reason="trajectory changed from first valid leg")
            legs.append(leg)
        pairs.append({"order": order, "legs": legs})
    metrics = {m: score_metric(pairs, m, same_binary=same_binary)
               for m in plan["metrics"]}

    def overall(key):
        return min((m[key] for m in metrics.values()), key=plan["priority"].index)

    return {"pairs": pairs, "metrics": metrics, "same_binary": same_binary,
            "classification": overall("classification"),
            "normal_classification": overall("normal_classification")}


def self_test(binary):
    # Two physical fixtures and four tiny CLI result fixtures exercise all
    # terminal states without treating expected negative controls as failures.
    clean, shunt = replay(binary, [canary(), canary(True)])["decks"]
    base = dict(schema="zams.result/2", status="COMPLETED", exit_code=0, summary={}, checks=[])
    observed = {"PASS": clean["verdict"], "FAIL": shunt["verdict"],
                "UNKNOWN": cli_verdict(dict(base, exit_code=5), 5),
                "MULTISTABLE": cli_verdict(dict(base, summary={"distinct_ops": 2}), 0),
                "VACUOUS": cli_verdict(dict(base, checks=[{"status": "UNEXERCISED"}]), 0),
                "INCOMPLETE": cli_verdict(dict(base, exit_code=4), 4)}
    ok = all(observed[v] == v for v in VERDICTS)
    ok &= all(r["verdict"] == "FAIL" and r.get("permanent_shunt_s") == 1e-15
              for r in shunt["runs"])
    if hasattr(os, "wait4"):
        control = benchmark({"A": binary, "B": binary}, benchmark_plan(5), [canary()])
        aa, metrics = control["classification"], control["metrics"]
        normal = control["normal_classification"]
    else:
        # Keep the sign/spread control test available on hosts without wait4.
        leg = dict(verdict="PASS", wall_ns=1)
        pairs = [dict(order=o, legs=[leg, leg]) for o in benchmark_plan(5)["order"]]
        metrics = {"wall_ns": score_metric(pairs, "wall_ns", same_binary=True)}
        aa = metrics["wall_ns"]["classification"]
        normal = metrics["wall_ns"]["normal_classification"]
    ok &= aa == "INCONCLUSIVE" and all(
        m["normal_classification"] == "INCONCLUSIVE" for m in metrics.values())
    return dict(schema="zams.replay.selftest/1", corpus_class="synthetic_selftest",
                eligible_for_rev3_claim=False, verdict="PASS" if ok else "FAIL",
                verdicts=observed, aa_classification=aa, aa_normal_classification=normal,
                aa_metrics=metrics,
                canary=clean, injected_shunt=shunt)


def provenance(binaries):
    def read(*args):
        return subprocess.check_output(args, cwd=inputs.ROOT, text=True, stderr=subprocess.PIPE).strip()
    head = read("git", "rev-parse", "HEAD")
    return dict(host=socket.gethostname(), head_sha=head, tree_sha=read("git", "rev-parse", head+"^{tree}"),
                cargo_incremental=0, cargo_lock_sha256=inputs.file_sha256(inputs.ROOT / "Cargo.lock"),
                rustc_version=read("rustc", "-vV"), **binary_hashes(binaries))


def scoreboard(frozen, binary_hash, raw_dir, results):
    inputs.require(inputs.SHA.fullmatch(binary_hash))
    return dict(schema="zams.replay.scoreboard/1", corpus_class=frozen["corpus_class"],
                manifest_sha256=frozen["manifest_sha256"], zams_sha256=binary_hash,
                eligible_for_rev3_claim=False, ineligible_reasons=["independent verification required"]
                + ([] if frozen["corpus_class"] == inputs.BLIND else ["non-blind corpus"]),
                raw_dir=raw_dir, **results)


def executable(path):
    inputs.require(path and path.is_file() and os.access(path, os.X_OK), "expected executable")
    return path.resolve()


class Parser(argparse.ArgumentParser):
    def error(self, message):
        # argparse otherwise echoes arbitrary private paths on usage errors.
        raise inputs.ContractError("invalid arguments (see --help)")


def run(argv):
    parser = Parser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--self-test", action="store_true")
    mode.add_argument("--freeze", type=Path, metavar="DRAFT")
    mode.add_argument("--manifest", type=Path, metavar="FROZEN")
    mode.add_argument("--ab-ba", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--zams", type=Path)
    parser.add_argument("--ngspice", type=Path, help="ngspice executable for --freeze")
    parser.add_argument("--corpus-root", type=Path)
    parser.add_argument("--quarantine", type=Path)
    parser.add_argument("--frozen", type=Path, help="optional frozen corpus for --ab-ba")
    parser.add_argument("--binary-a", type=Path)
    parser.add_argument("--binary-b", type=Path)
    parser.add_argument("--pairs", type=int)
    args = parser.parse_args(argv)
    source = args.freeze or args.manifest or args.frozen
    inputs.require(bool(source) == bool(args.corpus_root) and (source or not args.quarantine))
    inputs.require(args.ab_ba or not any((args.binary_a, args.binary_b, args.frozen,
                                         args.pairs is not None)))
    inputs.require(bool(args.zams) == bool(args.self_test or args.manifest))
    inputs.require(args.freeze or not args.ngspice)
    out = inputs.output_path(args.out, [source, args.zams, args.ngspice, args.binary_a,
                                         args.binary_b, args.quarantine])
    if args.self_test:
        report = self_test(executable(args.zams))
        inputs.publish(out, report)
        print("Self-test", report["verdict"], "A/A", report["aa_classification"],
              "normal rule", report["aa_normal_classification"])
        return 0 if report["verdict"] == "PASS" else 1

    if source:
        blocked = inputs.quarantine(args.quarantine)
        ngspice = None
        if args.freeze:
            ngspice = executable(args.ngspice or Path(shutil.which("ngspice") or ""))
            inputs.require(not out.exists(), "freeze destination must be new")
        frozen, decks = inputs.manifest(inputs.read_json(source), args.corpus_root, blocked,
                                        ngspice=ngspice, output=out)
        if args.freeze:
            inputs.publish(out, frozen, frozen=True)
            return 0
    else:
        decks = [canary()]

    if args.ab_ba:
        inputs.require(hasattr(os, "wait4"), "paired measurements require wait4")
        binaries = {"A": executable(args.binary_a), "B": executable(args.binary_b)}
        plan = benchmark_plan(5 if args.pairs is None else args.pairs)
        identity = provenance(binaries)
        report = dict(schema="zams.replay.ab-ba/1", eligible_for_rev3_claim=False, threads=THREADS,
                      manifest_sha256=frozen["manifest_sha256"] if source else decks[0].spec["sha256"],
                      plan=plan, provenance=identity, classification="INCOMPLETE")
        inputs.publish(out, report)
        report.update(benchmark(binaries, plan, decks, identity=identity))
        inputs.require(identity == provenance(binaries), "changed session provenance")
        inputs.publish(out, report)
        print("AB/BA", report["classification"], "normal rule", report["normal_classification"])
        return 0 if report["classification"] == "IMPROVEMENT" else 1

    binary = executable(args.zams)
    binary_hash = inputs.file_sha256(binary)
    raw_dir = Path(tempfile.mkdtemp(prefix="replay-raw-", dir=out.parent))
    inputs.publish(raw_dir / "session.json", dict(manifest_sha256=frozen["manifest_sha256"],
                                                  zams_sha256=binary_hash))
    results = replay(binary, decks, raw_dir)
    inputs.require(inputs.file_sha256(binary) == binary_hash, "changed executable")
    inputs.publish(out, scoreboard(frozen, binary_hash, raw_dir.name, results))
    print(f"{results['passed']}/{results['total']} PASS")
    return 0 if results["verdict"] == "PASS" else 1


def main(argv=None):
    try:
        return run(argv)
    except inputs.ContractError as exc:
        print(exc, file=sys.stderr)
    except Exception:
        print("Replay input or execution error", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
