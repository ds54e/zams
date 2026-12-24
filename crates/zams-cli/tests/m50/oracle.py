"""Independent ngspice-47 transistor replay of a coupled SG13G2 run."""
import bisect
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

tests = Path(__file__).resolve().parents[1]
fixtures = tests / "cosim/psp103"

zams, bundle = map(Path, sys.argv[1:])
ng = bundle / "local/bin/ngspice"
assert "ngspice-47" in subprocess.check_output([ng, "--version"], text=True).split()
Path("psp103.osdi").symlink_to(bundle / "osdi/psp103.osdi")
models = bundle / "decks/ihp_sg13g2_lv_flat.mod"
devices = tests / "silicon_corpus/devices.inc"
decks = {}
for name in ("pll", "sar"):
    decks[name] = ((fixtures / f"{name}.sp").read_text().split(".tran")[0]
                   .replace("@MODELS@", str(models)).replace("@DEVICES@", str(devices)))
# A diode-connected PMOS supplies a load step. Measure its steady droop
# and time to re-enter the 1% recovery band after removing that load.
decks["rail"] = f"""SG13G2 load transient
.include "{models}"
.include "{devices}"
.option temp=27 tnom=27 reltol=1e-6 vntol=1e-9 abstol=1e-15 method=trap
Vdd vdd 0 1.2
Xpass out out vdd vdd pf
Cout out 0 50f
Iload out 0 PWL(0 10u 1000p 10u 1010p 90u 3500p 90u 3510p 10u)
"""
for name, body in decks.items():
    Path(name + ".sp").write_text(body + ".tran 1p 7000p 0 1p\n.end\n")

Path("top.sv").write_text((fixtures / "pll.sv").read_text() + "\n" +
                          (fixtures / "sar.sv").read_text() + """
module top(input feedback, cmp, output up, down, output [2:0] trial);
pll p(feedback,up,down);
sar s(cmp,trial);
endmodule
""")
pins = dict(islands={name: name + ".sp" for name in decks}, sample_ps=1,
            probes=["rail.out"], d2a=[], a2d=[])
for name in ("pll", "sar"):
    local = json.loads((fixtures / f"{name}.json").read_text())
    local = local["structure"]["settings"] | local["structure"]["ports"]
    for direction in ("d2a", "a2d"):
        for port in local[direction]:
            port["island"] = name
            if direction == "a2d":
                for threshold in ("low_ratio", "high_ratio"):
                    port[threshold] = local[threshold]
            pins[direction].append(port)
Path("pins.json").write_text(json.dumps(dict(schema_version=3, structure=dict(islands=pins["islands"], sample_ps=1, ports=dict(d2a=pins["d2a"], a2d=pins["a2d"])), observe=dict(probes=pins["probes"]))))


def legs(node, changes):
    # The analog side starts released. Change the two 50-ohm leg
    # conductances in 1 fs, without replacing the live supply by a constant.
    assert changes and changes[0][0] == 0
    for level, rail in (("1", "vdd"), ("0", "0")):
        old = 1e-9 if level == "0" else 0
        points = [f"0 {old}"]
        for fs, bit in changes:
            assert bit in ("0", "1")
            value = 0.02 if bit == level else 0
            if value != old:
                if fs:
                    points.append(f"{fs}f {old}")
                points.append(f"{fs+1}f {value}")
            old = value
        g = f"g{node}{level}"
        yield f"V{g} {g} 0 PWL({' '.join(points)})"
        yield f"B{g} {node} {rail} I=v({g})*v({node},{rail})"


def reference(name, probes, drives):
    body = decks[name]
    for port in pins["d2a"]:
        if port["island"] != name:
            continue
        nodes = port.get("nodes") or [port["node"]]
        for i, node in enumerate(nodes):
            label = port["port"] if len(nodes) == 1 else f"trial[{i}]"
            body += "\n".join(legs(node, drives[label])) + "\n"
    Path("oracle.sp").write_text(body + f"""
.control
pre_osdi ./psp103.osdi
set wr_singlescale
set numdgt=17
tran 0.25p 7000p 0 0.25p
wrdata {name}.dat {probes}
quit
.endc
.end
""")
    data = Path(name + ".dat")
    data.unlink(missing_ok=True)
    proc = subprocess.run([ng, "-b", "oracle.sp"], text=True, capture_output=True)
    assert proc.returncode == 0 and data.exists(), proc.stdout + proc.stderr
    rows = [list(map(float, s.split())) for s in data.read_text().splitlines()]
    assert math.isclose(rows[-1][0], 7e-9) and all(math.isfinite(x) for r in rows for x in r)
    return rows


def rail_metrics(rows):
    initial = rows[0][1]
    droop = initial - min(x for t, x in rows)
    assert droop > 0.02
    band = initial - 0.01 * droop
    i = max(i for i, (_, x) in enumerate(rows) if x < band)
    t, x = rows[i]
    u, y = rows[i+1]
    return droop, (t + (u-t)*(band-x)/(y-x))*1e12 - 3510


def compare(actual, expected):
    for a, b in zip(actual, expected):
        assert b > 0 and abs(a/b-1) <= 0.01, (a, b)


rail = rail_metrics(reference("rail", "v(out)", {}))
for tick, fs in (("1ps", 1000), ("100fs", 100), ("10fs", 10)):
    for threads in ("1", "20"):
        cmd = [zams, "cosim", "--sv", "top.sv", "--top", "top", "--connect", "pins.json",
               "--osdi", "psp103.osdi", "--threads", threads, "--tick", tick,
               "--wave-grid", "uniform"]
        proc = subprocess.run(cmd, text=True, capture_output=True)
        assert not proc.returncode, proc.stdout + proc.stderr
        trace = tuple(Path("cosim."+suffix).read_bytes() for suffix in ("xwf2", "events"))
        if threads == "1":
            saved = trace
        else:
            assert trace == saved
        drives = {}
        rises = []
        lines = trace[1].decode().splitlines()
        if fs != 1000:
            assert lines.pop(0) == f"#tick_fs={fs}"
        for line in lines:
            stamp, direction, port, value = line.split("\t")
            tick_word, fraction = stamp.split(".")
            t = int(tick_word) + int(fraction, 16) / 2**64
            if direction == "d2a":
                drives.setdefault(port, []).append((round(t * fs), value))
            if port == "feedback" and value == "1":
                rises.append(t * fs * 1e-15)
        ring = reference("pll", "v(y) v(vdd)", drives)
        # Apply the receiver hysteresis also in the independent replay. A
        # supply transient can recross the high threshold without rearming.
        oracle = []
        high = ring[0][1] > 0.45 * ring[0][2]
        for (t, a, ra), (u, b, rb) in zip(ring, ring[1:]):
            if high:
                if b <= 0.30 * rb:
                    high = False
                continue
            a -= 0.45*ra
            b -= 0.45*rb
            if a < 0 <= b:
                oracle.append(t - (u-t)*a/(b-a))
                high = True
        assert len(oracle) == len(rises) >= 10, (oracle, rises)
        frequency = lambda x: (len(x)-1)/(x[-1]-x[0])
        compare([frequency(rises)], [frequency(oracle)])
        adc = reference("sar", "v(cmp) v(vdd)", drives)
        times = [r[0] for r in adc]
        codes = []
        for start in (0, 3300):
            code = 0
            for sample in (1250, 2250, 3250):
                _, v, rail_v = adc[bisect.bisect_right(times, (start+sample)*1e-12)-1]
                assert v/rail_v < 0.4 or v/rail_v > 0.6
                code = 2*code + int(v/rail_v > 0.6)
            codes.append(code)
        assert [int(s.split()[-1], 2) for s in proc.stdout.splitlines()
                if s.startswith("SAR code ")] == codes == [5, 6]
        Path("wave.csv").unlink(missing_ok=True)
        subprocess.run([zams, "wave", "export", "cosim.xwf2", "--format", "csv", "--out", "wave.csv"], check=True)
        with open("wave.csv") as f:
            actual = rail_metrics([(float(r["time_s"]), float(r["v(rail.out)"]))
                                   for r in csv.DictReader(f)])
        compare(actual, rail)
        print(tick, threads, codes, frequency(rises), actual, flush=True)
