"""Cold ngspice-47 replay at the noisy charge-pump/filter to VCO interface."""
import json
import math
from pathlib import Path
import statistics
import struct
import subprocess
import sys

from replay import transitions


def prepare(bundle):
    fixtures = Path(__file__).resolve().parent
    # PSP103 white transient noise needs a white-only card. Retain every
    # foundry coefficient except the six unsupported flicker amplitudes.
    model = (bundle / "decks/ihp_sg13g2_lv_flat.mod").read_text()
    flicker = {"nfalw", "nfblw", "nfclw", "nfaedgelw", "nfbedgelw", "nfcedgelw"}
    clean = lambda s: s.split("=")[0] + "=0" if s.split("=")[0] in flicker else s
    Path("white.inc").write_text("\n".join(
        " ".join(map(clean, l.split())) if l.startswith("+") else l for l in model.splitlines()))
    deck = (fixtures / "pll.sp").read_text().replace("@MODELS@", "white.inc").replace(
        "@DEVICES@", str(fixtures.parent.parent / "silicon_corpus/devices.inc"))
    header, pump = deck.split("Idd", 1)
    pump, vco = pump.split("* Unity-gain", 1)
    # The original unity buffer is a unilateral, infinite-impedance cut.
    # Keep the entire transistor charge pump and its loop filter on the noisy side.
    Path("pump.sp").write_text(header + "Idd" + pump +
                              ".trannoise fmax=2g seed=83\n.tran 1p 7000p\n.end\n")
    Path("vco.sp").write_text(header + "* Unity-gain" + vco.replace(
        "Gtune", "Vdd vdd 0 1.2\nRctrl ctrl 0 1g\nGtune"))
    Path("pll.sv").write_text((fixtures / "pll_jitter.sv").read_text())
    pins = json.loads((fixtures / "pll.json").read_text())
    for pin in pins["structure"]["ports"]["d2a"]:
        pin["island"] = "pump"
    pins["structure"]["ports"]["a2d"][0]["island"] = "ring"
    pins["structure"]["islands"] = {"pump": "pump.sp", "ring": "vco.sp"}
    pins["structure"]["ports"].update(
                a2d_real=[dict(port="control", node="pump.ctrl", delta_abs=0.002)],
                d2a_real=[dict(port="tune", node="ring.ctrl", r_ohm=1)])
    pins["report"] = dict(jitter=dict(node="ring.y", threshold_v=0.54, period_ps=420, start_ps=2000))
    Path("map.json").write_text(json.dumps(pins))


def reference(ng, log):
    events = list(transitions(log))
    highs = lambda pin: [t for t, d, p, v in events if (d, p, v) == ("d2a", pin, "1")]
    assert highs("up") == list(range(210, 7001, 420))
    fb = [t for t, d, p, v in events if (d, p, v) == ("a2d", "feedback", "1") and t > 0]
    assert highs("down") == [math.ceil(t) for t in fb]
    words = [(t, struct.unpack(">d", bytes.fromhex(v))[0])
             for t, d, p, v in events if (d, p) == ("d2a_real", "tune")]
    assert len(words) > 10 and words[0][0] == 0
    points = ["0 0"]
    old = 0.
    for t, v in words:
        assert t.is_integer() and math.isfinite(v)
        if t:
            points.append(f"{int(t)}p {old}")
        points.append(f"{int(t)*1000 + 1}f {v}")
        old = v
    body = Path("vco.sp").read_text().split(".tran ")[0]
    data = log.with_suffix(".dat")
    Path("ref.sp").write_text(body + f"""
Vtune driver 0 PWL({' '.join(points)})
Rtune driver ctrl 1
.control
pre_osdi ./psp103.osdi
set wr_singlescale
set numdgt=17
tran 0.1p 7000p 0 0.1p
wrdata {data} v(y)
quit
.endc
.end
""")
    subprocess.run([ng, "-n", "-b", "ref.sp"], check=True, stdout=subprocess.DEVNULL)
    edges = []
    prev = None
    for line in data.read_text().splitlines():
        t, y = map(float, line.split())
        assert math.isfinite(y)
        if prev:
            t0, y0 = prev
            assert 0 <= t-t0 <= 0.100001e-12
            if y0 < 0.54 <= y:
                edge = t0 + (t-t0) * (0.54-y0)/(y-y0)
                if edge >= 2e-9:
                    edges.append(edge)
        prev = t, y
    assert math.isclose(t, 7e-9) and len(edges) >= 10
    periods = [b-a for a, b in zip(edges, edges[1:])]
    errors = [[t-420e-12 for t in periods], [b-a for a, b in zip(periods, periods[1:])],
              [t-edges[0]-k*420e-12 for k, t in enumerate(edges)]]
    feedback = [t * 1e-12 for t, d, p, v in events
                if d == "a2d" and p == "feedback" and v == "1" and t >= 2000]
    assert len(feedback) == len(edges)
    peak = max(abs(t-u) for t, u in zip(feedback, edges))
    print(log.name, "max rising-edge error_ps", peak*1e12)
    assert peak <= 1e-12
    return len(edges), errors


def check(cli, bundle, xezim):
    prepare(bundle)
    ng = bundle / "bin/ngspice"
    assert "ngspice-47" in subprocess.check_output([ng, "--version"], text=True)
    lib = bundle / "osdi/psp103.osdi"
    Path("psp103.osdi").symlink_to(lib)
    def run(tag, threads, backend, gain):
        opts = ["--digital-backend", backend] + (["--digital-bin", xezim] if backend == "xezim" else [])
        # Scale only the pump island, preserving the same cell grid on the quiet run.
        pump.write_text(source.replace("seed=83", f"seed=83 scale={gain}"))
        proc = subprocess.run(
            [cli, "cosim", "--sv", "pll.sv", "--top", "pll", "--connect", "map.json",
             "--osdi", lib, "--threads", threads, "--wave-out", tag+".zwf",
             "--event-log", tag+".events", *opts], capture_output=True, text=True)
        # The quiet run defines the floor. With pump noise only the excess
        # TIE variance remains below that floor. Both runs must report exit 5.
        assert proc.returncode == 5, proc
        values = dict(line.split(" = ") for line in proc.stdout.splitlines()
                      if line.startswith("jitter_"))
        below = ("tie",) if gain else ("period", "c2c", "tie")
        expected = {f"jitter_{m}_sigma_excess_s" for m in below}
        assert {k for k, v in values.items() if v == "unresolved"} == expected, proc
        assert {line for line in proc.stderr.splitlines() if line.endswith(": INCONCLUSIVE")} == {
            f"{key}: INCONCLUSIVE" for key in expected
        }, proc
        return values

    pump = Path("pump.sp")
    source = pump.read_text()
    quiet = run("quiet", "1", "icarus", 0)
    baseline = None
    for tag, threads, backend, gain in [("quiet", "1", "icarus", 0)] + [
            (b+t, t, b, 10) for b in ("icarus", "xezim") for t in ("1", "20")]:
        result = run(tag, threads, backend, gain) if gain else quiet
        log = Path(tag+".events")
        count, errors = reference(ng, log)
        assert int(float(result["jitter_edges"])) == count
        for metric, sequence in zip(("period", "c2c", "tie"), errors):
            rms = math.sqrt(statistics.mean(x*x for x in sequence))
            sigma = statistics.pstdev(sequence)
            key = "jitter_"+metric
            for suffix, target in [("_rms_s", rms), ("_sigma_s", sigma)]:
                err = abs(float(result[key+suffix]) - target)
                print(tag, key+suffix, "ngspice_ps", target*1e12, "error_ps", err*1e12, flush=True)
                assert err <= 1e-12
            assert result[key+"_sigma_floor_s"] == quiet[key+"_sigma_s"]
        if gain:
            assert abs(float(result["jitter_period_sigma_s"]) -
                       float(quiet["jitter_period_sigma_s"])) > 1e-12
            if baseline is None:
                baseline, baseline_log = result, log.read_bytes()
            else:
                assert result == baseline and log.read_bytes() == baseline_log


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
