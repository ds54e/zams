"""Cold-replay the SV drives with ngspice-47 and check every hysteretic A2D edge."""
import json
import math
from pathlib import Path
import re
import subprocess
import sys


def transitions(log):
    for line in log.read_text().splitlines():
        timestamp, direction, port, value = line.split("\t")
        ps, fraction = timestamp.split(".")
        yield int(ps) + int(fraction, 16) / 2**64, direction, port, value


def legs(node, changes, pins):
    # The operating point has all pins released. Ramp each rail conductance
    # over 1 fs at a recorded drive tick, including the first drive at t=0.
    assert changes and changes[0][0] == 0, node
    states = {"0": (0., 1 / pins.get("rlo", 50)), "1": (1 / pins.get("rhi", 50), 0.)}
    released = (0., 1 / pins.get("rz", 1e9))
    cards = []
    for i, rail in enumerate(("vdd", "0")):
        old = released[i]
        points = [f"0 {old}"]
        for tick, value in changes:
            assert tick.is_integer()
            new = states[value][i]
            if new != old:
                if tick:
                    points.append(f"{int(tick)}p {old}")
                points.append(f"{int(tick) * 1000 + 1}f {new}")
            old = new
        g = f"g_{node}_{i}"
        cards.append(f"V{g} {g} 0 PWL({' '.join(points)})" if len(points) > 1
                     else f"V{g} {g} 0 {old}")
        cards.append(f"B{g} {node} {rail} I=v({g})*v({node},{rail})")
    return cards


def cross(rows, low, high):
    # Thresholds track the independently solved live supply, including droop.
    rows = iter(rows)
    t0, v0, rail0 = next(rows)
    if v0 >= high * rail0:
        state = "1"
    elif v0 <= low * rail0:
        state = "0"
    else:
        raise ValueError("ambiguous initial receiver state")
    edges = [(0., state)]
    for t, v, rail in rows:
        assert 0 < t - t0 <= 0.100001e-12 and rail > 0
        ratio = low if state == "1" else high
        a, b = v0 - ratio * rail0, v - ratio * rail
        if (state == "1" and b <= 0) or (state == "0" and b >= 0):
            state = "0" if state == "1" else "1"
            edges.append(((t0 + (t - t0) * a / (a - b)) * 1e12, state))
        t0, v0, rail0 = t, v, rail
    return edges


def replay(bundle, deck, pin_map, log, work=Path(".")):
    binary = bundle / "local/bin/ngspice"
    assert "ngspice-47" in subprocess.check_output([binary, "--version"], text=True).split()
    structure = json.loads(pin_map.read_text())["structure"]
    pins = structure | structure.get("settings", {}) | structure["ports"]
    assert pins["sample_ps"] == 1
    events = list(transitions(log))
    cards = []
    for port in pins["d2a"]:
        nodes = port.get("nodes") or [port["node"]]
        for i, node in enumerate(nodes):
            label = port["port"] if len(nodes) == 1 else f"{port['port']}[{i}]"
            changes = [(t, v) for t, d, p, v in events if d == "d2a" and p == label]
            cards.extend(legs(node, changes, pins))
    receiver, = pins["a2d"]
    actual = [(t, v) for t, d, p, v in events if d == "a2d" and p == receiver["port"]]
    body, end = deck.read_text().rsplit(".tran ", 1)
    _, stop, end_card = end.split()
    assert end_card == ".end" and re.fullmatch(r"[0-9]+p", stop)
    # pre_osdi treats quotes literally. Use a local name even for bundles in paths with spaces.
    (work / "psp103.osdi").symlink_to(bundle / "osdi/psp103.osdi")
    deck_ng = work / "replay.sp"
    reference = receiver.get("ref_node", "vdd")
    deck_ng.write_text(body + "\n".join(cards) + f"""
.control
pre_osdi ./psp103.osdi
set wr_singlescale
set numdgt=17
tran 0.1p {stop} 0 0.1p
wrdata replay.dat v({receiver['node']}) v({reference})
quit
.endc
.end
""")
    result = subprocess.run([binary, "-b", deck_ng.name], cwd=work, capture_output=True, text=True)
    if result.returncode or "aborted" in result.stderr.lower() or not (work / "replay.dat").exists():
        raise ValueError(result.stdout + result.stderr)
    differential = "ref_node" in receiver
    def samples(data):
        last = None
        for line in data:
            t, v, ref = map(float, line.split())
            assert all(map(math.isfinite, (t, v, ref)))
            if last is None:
                assert t == 0
            elif t == last[0]:
                # ngspice can print the same binary64 time for several solves
                # at a late PWL breakpoint. Coalesce only roundoff-level changes.
                assert abs(v - last[1]) <= 32 * math.ulp(v)
                assert abs(ref - last[2]) <= 32 * math.ulp(ref)
                continue
            last = (t, v, ref)
            yield (t, v-ref, 1.) if differential else (t, v, ref)
        assert math.isclose(last[0], int(stop[:-1]) * 1e-12, rel_tol=1e-12)

    thresholds = ((receiver["vdiff_low"], receiver["vdiff_high"]) if differential
                  else (pins["low_ratio"], pins["high_ratio"]))
    with (work / "replay.dat").open() as data:
        oracle = cross(samples(data), *thresholds)
    assert len(oracle) >= 3 and [v for t, v in oracle] == [v for t, v in actual], (oracle, actual)
    worst = max(abs(a - b) for (a, _), (b, _) in zip(oracle, actual))
    print(f"{receiver['port']} ngspice-47 crossings={len(oracle)-1} max_error_ps={worst:.6f}", flush=True)
    assert worst <= 1., (oracle, actual)
    return oracle, worst


if __name__ == "__main__":
    replay(*map(Path, sys.argv[1:]))
