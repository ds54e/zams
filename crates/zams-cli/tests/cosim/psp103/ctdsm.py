"""Independent RC loop filter, clocked latch, decimation and aperture oracles."""
import cmath
import csv
import math
import re
import shutil
import struct
import subprocess
import sys
from bisect import bisect_left, bisect_right
from pathlib import Path

from replay import transitions


N, BIN, OSR = 32, 3, 2
DECIMATION = 4
PERIOD, STOP = 1024, 136000  # ps


def cold_replay(bundle, commands):
    ng = bundle / "local/bin/ngspice"
    assert "ngspice-47" in subprocess.check_output([ng, "--version"], text=True).split()
    assert commands[0] == (0, 0.125)
    points = ["0 0.125"]
    old = 0.125
    for ps, value in commands[1:]:
        assert ps.is_integer() and value in (0., 0.25) and value != old
        points.extend([f"{ps:.0f}p {old}", f"{ps + 4:.0f}p {value}"])
        old = value

    # A buffered gm-C stage gives gm/C = 5e8 rad/s and gm*R = 16.
    # Only the recorded DAC commands enter this independent transient.
    deck = Path("dut.sp").read_text().split(".tran")[0]
    Path("psp103.osdi").symlink_to(bundle / "osdi/psp103.osdi")
    Path("oracle.sp").write_text(deck + f"""
Vdrive drive cm PWL({' '.join(points)})
Rdac drive dac 64
Gfilter 0 state vin dac 0.5m
Cfilter state 0 1p
Rleak state 0 32k
Ebuffer integ cm state 0 1
.control
pre_osdi ./psp103.osdi
set numdgt=17
set wr_singlescale
tran 1p {STOP}p 0 1p
wrdata oracle.dat v(integ,cm) v(dac,cm) v(cmp) v(cmpb) v(sample) v(vdd) i(vdd)
quit
.endc
.end
""")
    proc = subprocess.run([ng, "-b", "oracle.sp"], capture_output=True, text=True)
    assert proc.returncode == 0 and "aborted" not in proc.stderr.lower(), proc.stdout + proc.stderr
    with Path("oracle.dat").open() as data:
        cols = list(zip(*(map(float, line.split()) for line in data)))
    assert all(math.isfinite(x) for column in cols for x in column)
    times = [t * 1e12 for t in cols[0]]
    assert times[0] == 0 and math.isclose(times[-1], STOP, abs_tol=1e-6)
    assert all(0 <= b-a < 1.00001 for a, b in zip(times, times[1:]))
    return times, *cols[1:]


def at(times, values, t):
    i = min(max(1, bisect_left(times, t)), len(times)-1)
    weight = (t-times[i-1]) / (times[i]-times[i-1])
    return values[i-1] + weight * (values[i] - values[i-1])


def crossings(times, volts, supply):
    state = 0
    assert volts[0] < 0.4 * supply[0]
    result = []
    for i in range(1, len(times)):
        threshold = 0.4 if state else 0.55
        b = volts[i] - threshold * supply[i]
        if (state and b <= 0) or (not state and b >= 0):
            a = volts[i-1] - threshold * supply[i-1]
            t = times[i-1] + (times[i]-times[i-1]) * a / (a-b)
            state = 1-state
            result.append((t, state))
    return result


def departures(times, volts, supply):
    # Physical hold starts when the comparator leaves its valid level.
    # Interpolate VIL on a rise and VIH on a fall in the ngspice samples.
    result = []
    for i in range(1, len(times)):
        for threshold, direction in [(0.4, 1), (0.55, -1)]:
            a = volts[i-1] - threshold * supply[i-1]
            b = volts[i] - threshold * supply[i]
            if direction * a <= 0 < direction * b:
                result.append(times[i-1] + (times[i]-times[i-1]) * a / (a-b))
    return result


def margins(clocks, arrivals, departures):
    before, after = [], []
    for clock in clocks:
        i = bisect_left(arrivals, clock)
        if i:
            before.append(clock - arrivals[i-1])
        i = bisect_left(departures, clock)
        if i < len(departures):
            after.append(departures[i] - clock)
    return min(before) - 20, min(after) - 20


def spectrum(codes):
    mean = sum(codes) / N
    windowed = [(x - mean) * (1 - math.cos(math.tau * i / N)) / 2 for i, x in enumerate(codes)]
    signal = residual = 0.
    for k in range(1, N // (2 * OSR) + 1):
        tone = sum(x * cmath.exp(-1j * math.tau * k * i / N) for i, x in enumerate(windowed))
        if abs(k - BIN) <= 1:
            signal += abs(tone)**2
        else:
            residual += abs(tone)**2
    return 10 * math.log10(signal / residual)


def check(bundle, log, report):
    events = list(transitions(log))
    commands = [(t, struct.unpack(">d", bytes.fromhex(v))[0])
                for t, d, p, v in events if (d, p) == ("d2a_real", "dac_word")]
    times, integ, dac, cmp, cmpb, capture, supply, current = cold_replay(bundle, commands)
    scalars = {k: float(v) for k, v in (line.split(" = ") for line in report if " = " in line)}
    clocks, data = [], []
    wire = {}
    for name, volts in [("capture", capture), ("cmp", cmp)]:
        ref = crossings(times, volts, supply)
        observed = [(t, int(v)) for t, d, p, v in events if t > 0 and (d, p) == ("a2d", name)]
        assert [v for _, v in ref] == [v for _, v in observed], name
        worst = max(abs(a-b) for (a, _), (b, _) in zip(ref, observed))
        print(f"{name}: {len(ref)} transitions, max ngspice edge error {worst:.4f} ps")
        assert worst < 1., (name, worst)
        wire[name] = [math.ceil(t) for t, bit in observed if name == "cmp" or bit]
        if name == "capture":
            clocks = [t for t, bit in ref if bit]
        else:
            data = [t for t, _ in ref]

    # Resolve both rails independently at every SV sampling tick. Verify even
    # repeated decisions where no new DAC word was emitted.
    ticks = [math.ceil(t) for t in clocks]
    assert ticks == list(range(793, STOP+1, PERIOD))
    bits, expected = [], [(0, 0.125)]
    for t in ticks:
        pos, neg = at(times, cmp, t), at(times, cmpb, t)
        rail = at(times, supply, t)
        assert min(pos, neg) < 0.4 * rail and max(pos, neg) > 0.55 * rail, (t, pos, neg)
        bit = int(pos > neg)
        bits.append(bit)
        if expected[-1][1] != bit * 0.25:
            expected.append((t, bit * 0.25))
    assert commands == expected
    words = [(ticks[i-1], sum(bits[i-DECIMATION:i]))
             for i in range(DECIMATION, len(bits)+1, DECIMATION)]
    actual = [tuple(map(int, line.split()[1:])) for line in report if line.startswith("CTDSM ")]
    assert words == actual and len(words) > N, (words, actual)
    codes = [code for _, code in words[:N]]
    sndr = spectrum(codes)
    enob = (sndr - 1.76)/6.02
    assert sndr > 15 and abs(sndr - scalars["adc_sinad_db"]) < 1e-9
    assert abs(enob - scalars["adc_enob"]) < 1e-9

    first, end = words[0][0], words[N][0]
    assert end-first == N*DECIMATION*PERIOD
    power = [-v*i for v, i in zip(supply, current)]
    lo, hi = bisect_right(times, first), bisect_left(times, end)
    ts = [first, *times[lo:hi], end]
    watts = [at(times, power, first), *power[lo:hi], at(times, power, end)]
    energy = sum((p + q) * (b - a) * 0.5e-12 for a, b, p, q in zip(ts, ts[1:], watts, watts[1:]))
    assert energy > 0
    measured = scalars["adc.aperture_work"]
    assert math.isclose(measured, energy, rel_tol=0.005), (measured, energy)
    bw = 1e12 / (2 * OSR * DECIMATION * PERIOD)
    walden = energy / (N * 2**enob)
    schreier = sndr + 10*math.log10(bw / (energy/((end-first)*1e-12)))
    assert math.isclose(scalars["adc_fom_walden_j"] * N * 2**enob, measured, rel_tol=1e-9)
    for key, value in [("walden_j", walden), ("walden_2bw_j", walden*OSR)]:
        assert math.isclose(scalars["adc_fom_"+key], value, rel_tol=0.005), (key, value)
    assert abs(scalars["adc_fom_schreier_db"] - schreier) < 0.022
    print(f"{sndr:.3f} dB SNDR, {enob:.3f} ENOB, ngspice aperture {energy:.5g} J, "
          f"Walden {walden:.5g} J/step, Schreier {schreier:.3f} dB")

    near = departures(times, cmp, supply)
    assert len(near) == len(data) and all(a <= b for a, b in zip(near, data))
    # Separate setup and hold searches require a stable comparator at capture.
    # A clock during a transition must never skip both ends of that window.
    for departure, arrival in zip(near, data):
        i = bisect_left(clocks, departure)
        assert i == len(clocks) or clocks[i] > arrival, (departure, clocks[i], arrival)
    for domain, slacks in [("physical", margins(clocks, data, near)),
                           ("wire", margins(wire["capture"], wire["cmp"], wire["cmp"]))]:
        for side, expected_ps in zip(("setup", "hold"), slacks):
            actual_ps = scalars[f"timing_decision_{domain}_{side}_slack_s"] * 1e12
            print(f"{domain} {side}: {actual_ps:.3f} ps, reference {expected_ps:.3f} ps")
            assert actual_ps > 0 and abs(actual_ps-expected_ps) < (1 if domain == "physical" else 1e-8)

    with Path("samples.csv").open() as f:
        samples = list(csv.DictReader(f))
    assert len(samples) == STOP // 4 + 1
    assert all(abs(float(row["time_s"]) * 1e12 - i * 4) < 1e-7 for i, row in enumerate(samples))
    for node, reference, limit in [("integ", integ, 0.00005), ("dac", dac, 0.0005)]:
        errors = [abs(float(s[f"v(adc.{node})"]) - float(s["v(adc.cm)"])
                      - at(times, reference, float(s["time_s"])*1e12)) for s in samples]
        print(f"{node}: peak differential voltage error {max(errors):.6g} V")
        assert all(e < limit for e in errors), (node, limit)


def signoff(zams, example, bundle, xezim):
    for file in ["dut.sp", "filter.va", "map.json", "decimator.sv"]:
        shutil.copyfile(example / file, file)
    shutil.copyfile(bundle / "decks/ihp_sg13g2_lv_flat.mod", "models.inc")
    shutil.copyfile(example.parents[1] / "tests/silicon_corpus/devices.inc", "devices.inc")
    args = [zams, "cosim", "--sv", "decimator.sv", "--top", "decimator",
            "--connect", "map.json", "--osdi", bundle / "osdi/psp103.osdi",
            # Resolve regeneration of the StrongARM latch within the 1 ps edge budget.
            "--wave-grid", "uniform", "--threads", "1", "--max-step", "0.5p"]
    baseline = None
    for backend, binary in [("icarus", "iverilog"), ("xezim", xezim)]:
        checkpoint = backend + ".cut"
        for mode, options in [("cold", []), ("save", ["--save-state", checkpoint, "--save-at", "67100ps"]),
                              ("restore", ["--restart", checkpoint])]:
            name = f"{backend}-{mode}"
            wave, log = Path(name + ".zwf"), Path(name + ".events")
            proc = subprocess.run([*args, "--digital-backend", backend, "--digital-bin", binary,
                                   "--wave-out", wave, "--event-log", log, *options],
                                  text=True, capture_output=True)
            assert proc.returncode == 0, f"{name}\n{proc.stdout}\n{proc.stderr}"
            report = proc.stdout.splitlines()
            if mode == "save":
                seal = int(re.search(r"saved cosim checkpoint at (\d+) ps", proc.stderr)[1])
                assert 67100 <= seal < 68124 and Path(checkpoint).stat().st_size > 0
            if mode == "restore":
                assert int(re.search(r"^exchanges_replay=(\d+)$", proc.stdout, re.M)[1]) > 0
            metrics = [s for s in report if " = " in s or
                       s.startswith(("event_log_hash=", "committed_trajectory_hash="))]
            for key in ("event_log_hash", "committed_trajectory_hash"):
                assert re.search(rf"^{key}=[0-9a-f]{{16}}$", proc.stdout, re.M), (name, key)
            codes = [s for s in report if s.startswith("CTDSM ")]
            if baseline is None:
                subprocess.run([zams, "wave", "export", wave, "--format", "csv", "--out", "samples.csv"], check=True)
                check(bundle, log, report)
                baseline = wave.read_bytes(), log.read_bytes(), metrics, codes
            assert wave.read_bytes() == baseline[0], f"{name} waveform differs"
            assert log.read_bytes() == baseline[1], f"{name} electrical events differ"
            assert metrics == baseline[2], f"{name} scalar or trajectory difference"
            expected = baseline[3]
            if mode == "restore":
                expected = [s for s in expected if int(s.split()[1]) > seal]
            assert codes == expected, f"{name} decimator stream differs"
            print(f"{name}: exact waveform, events, metrics and codes", flush=True)


if __name__ == "__main__":
    signoff(*map(Path, sys.argv[1:]))
