"""Reproduce the event-by-event and stepped-sine gates using Python 3 and ngspice-47."""
import argparse
import cmath
import math
import struct
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

TAU = math.tau
T = 1e-6
DECK = Path(__file__).with_name("buck.sp").resolve()
FREQUENCIES = (10000, 100000, 400000, 450000)


def exact(hz, amplitude=1e-5):
    # Both switch words have identical Thevenin resistance. Integrate
    # their rectangular excitation analytically between comparator events.
    # The periodic LC state has no boundary term over the coherent window.
    w = TAU * hz

    def edge(t, duration, slope):
        lo, hi = t, t + duration
        for _ in range(55):
            mid = (lo + hi) / 2
            guard = (mid - t) / duration - 0.5 - slope * amplitude * math.sin(w * mid)
            if guard > 0:
                hi = mid
            else:
                lo = mid
        return (lo + hi) / 2

    periods = 100
    integral = 0j
    for i in range(periods):
        rise = edge(i * T + 5e-9, 10e-9, -1)
        fall = edge(i * T + 15.001e-9, 970e-9, 1)
        integral += (cmath.exp(-1j * w * rise) - cmath.exp(-1j * w * fall)) / (1j * w)
    r = 1 / (1 / 0.02 + 1e-6)
    drive = 12 * r * (1 / 0.02 - 1e-6) * integral * 2j / (amplitude * periods * T)
    admittance = 1 / 6 + 1j * w * 10e-6
    out = drive / (1 + (r + 1j * w * 10e-6) * admittance)
    return out, out * (1 + 1j * w * 10e-6 * admittance)


def ngspice(binary, hz, divisor, feedback=False):
    amplitude = 0.02
    h = T / divisor
    start, stop = 1.8e-3, 1.9e-3
    deck = DECK.read_text().split(".tran")[0].replace(
        "ctrl 0 0.5", f"ctrl 0 sin(0.5 {amplitude} {hz})")
    signals = ("v(out)", "v(sw)")
    if feedback:
        start, stop = 1e-4, 2e-4
        signals = ("v(ret)", "v(ctrl)")
        deck = DECK.with_name("feedback.sp").read_text().split(".tran")[0].replace(
            "Vprobe ret ctrl 0", f"Vprobe ret ctrl sin(0 {amplitude} {hz})")
    deck += f""".options reltol=1e-7 abstol=1e-11 vntol=1e-9
.save {" ".join(signals)}
.tran {h} {stop} {start - h * 2} {h}
.end
"""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path / "tone.sp").write_text(deck)
        result = subprocess.run(
            [binary, "-n", "-b", "-r", "tone.raw", "tone.sp"],
            cwd=tmp, capture_output=True, check=True,
        )
        header, data = (path / "tone.raw").read_bytes().split(b"Binary:\n", 1)
        assert all(v.encode() in header for v in signals), (header, result.stderr)
        order = header.index(signals[0].encode()) < header.index(signals[1].encode())
        samples = struct.iter_unpack("ddd", data)
        prev = next(samples)
        assert prev[0] <= start
        sums = [0j, 0j]
        for row in samples:
            a, b = max(prev[0], start), min(row[0], stop)
            if b > a:
                # Integrate the actual variable time grid, clipping the first
                # and last intervals. The factor of two cancels in the DFT.
                weights = [cmath.exp(-1j * TAU * hz * t) for t in (a, b)]
                for k in (1, 2):
                    slope = (row[k] - prev[k]) / (row[0] - prev[0])
                    sums[k - 1] += (b - a) * sum(
                        z * (prev[k] + slope * (t - prev[0]))
                        for t, z in zip((a, b), weights)
                    )
            prev = row
        assert prev[0] >= stop - 1e-15, result.stderr[-500:]
        if not order:
            sums.reverse()
        return [v * 1j / ((stop - start) * amplitude) for v in sums]


def polar(z):
    return 20 * math.log10(abs(z)), math.degrees(cmath.phase(z))


def gate(z, db, degrees):
    a, b = polar(z)
    assert abs(a) <= db and abs(b) <= degrees, (a, b)


def response(binary, first, *args):
    table = subprocess.check_output([binary, *args], text=True)
    fields = table.splitlines()[-1].split(",")
    return complex(*map(float, fields[first:first + 2]))


def report(hz, name, measured, a, b, ref=None):
    def pair(z):
        db, deg = polar(z)
        return f"{db:11.6f} {deg:11.6f}"

    print(f"{hz:6d} {name:7s}", pair(measured), pair(a), pair(b), pair(measured / b),
          pair(measured / ref) if ref is not None else "", flush=True)
    gate(a / b, 0.15, 1)
    gate(measured / a, 0.5, 3)
    gate(measured / b, 0.5, 3)
    if ref is not None:
        gate(measured / ref, 0.05, 0.3)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("zams")
    parser.add_argument("ngspice")
    args = parser.parse_args()
    version = subprocess.check_output([args.ngspice, "--version"], text=True)
    if "ngspice-47" not in version or not __debug__:
        parser.error("use ngspice-47 and run Python with assertions enabled")
    print("    Hz probe            Zams dB/deg       ng T/2000 dB/deg       ng T/4000 dB/deg"
          "       Δ T/4000 dB/deg          Δ exact dB/deg")
    with ThreadPoolExecutor(4) as pool:
        refs = {
            (f, d): pool.submit(ngspice, args.ngspice, f, d)
            for f in FREQUENCIES for d in (2000, 4000)
        }
    for hz in FREQUENCIES:
        for i, node in enumerate(("out", "sw")):
            pac = response(
                args.zams, 3, "pss", "--pac", "--netlist", str(DECK),
                "--probe", f"v({node})", "--source", "Vctrl", "--period", "1u",
                "--frequency", str(hz),
            )
            a, b = [refs[hz, d].result()[i] for d in (2000, 4000)]
            report(hz, "PAC-" + node, pac, a, b, exact(hz)[i])
        tv = response(
            args.zams, 1, "stb", "--fra", "--netlist", str(DECK.with_name("feedback.sp")),
            "--probe", "Vprobe", "--period", "1u", "--start", str(hz), "--fra-volts", "20m",
        )
        ratios = []
        for divisor in (2000, 4000):
            ret, drv = ngspice(args.ngspice, hz, divisor, True)
            ratios.append(-ret / drv)
        report(hz, "FRA-Tv", tv, *ratios)


if __name__ == "__main__":
    main()
