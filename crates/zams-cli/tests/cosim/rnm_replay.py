"""Cold ngspice-47 replay of the two independent, slew-limited (g, j) stamps."""
import bisect
import math
from pathlib import Path
import struct
import subprocess
import sys

from psp103.replay import transitions


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def coefficients(edits, initial, duration, stamp):
    """PWL knots in ps. A command inside the last segment truncates it."""
    knots = [(0, *initial)]
    words = {}
    for t, updated in sorted(edits.items()):
        words.update(updated)
        target = stamp(words)
        if knots[-1][1:] == target:
            continue
        end, g, j = knots[-1]
        if t < end:
            start, g0, j0 = knots[-2]
            u = (t - start) / (end - start)
            g, j = (1-u)*g0 + u*g, (1-u)*j0 + u*j
            knots.pop()
        if knots[-1][0] < t:
            knots.append((t, g, j))
        knots.append((t + duration, *target))
    return knots


def main():
    events = list(transitions(Path(sys.argv[1])))
    cards = []
    for idx, (ports, initial, duration, stamp, commands) in enumerate([
        (("g", "j"), (0.01, 0.005), 8, lambda w: (w["g"], w["j"]), [0, 4, 8, 16]),
        (("v", "r"), (0, 0), 4, lambda w: (1/w["r"], w["v"]/w["r"]) if w["r"] else (0, 0), [0, 3, 30]),
    ]):
        edits = {}
        for t, direction, port, bits in events:
            if direction == "d2a_real" and port in ports:
                edits.setdefault(t, {})[port] = struct.unpack(">d", bytes.fromhex(bits))[0]
        require(sorted(edits) == commands, f"unexpected {ports} command times: {sorted(edits)}")
        knots = coefficients(edits, initial, duration, stamp)
        if idx == 0:
            # The reversal at 8 ps starts halfway to the discarded 12 ps target.
            require([k[0] for k in knots] == [0, 4, 8, 16, 24], f"unexpected knots: {knots}")
            require(all(math.isclose(x, 0.02) for x in knots[2][1:]), f"wrong reversal: {knots[2]}")
        for col, coeff in enumerate(("g", "j"), 1):
            points = " ".join(f"{k[0]}p {k[col]:.17g}" for k in knots)
            cards.append(f"V{coeff}{idx} {coeff}{idx} 0 PWL({points})")
        cards.append(f"Bleg{idx} pad 0 I=v(g{idx})*v(pad)-v(j{idx})")

    deck = Path("pad.sp").read_text().split(".tran")[0]
    Path("oracle.sp").write_text(deck + "\n".join(cards) + """
.control
set wr_singlescale
set numdgt=17
tran 0.005p 42p 0 0.005p
wrdata oracle.dat v(pad)
quit
.endc
.end
""")
    ng = Path(sys.argv[2]) / "local/bin/ngspice"
    version = subprocess.check_output([ng, "--version"], text=True)
    require("ngspice-47" in version.split(), f"expected ngspice-47 at {ng}")
    subprocess.run([ng, "-b", "oracle.sp"], check=True, stdout=subprocess.DEVNULL)
    times, volts = zip(*(map(float, row.split()) for row in Path("oracle.dat").read_text().splitlines()))
    require(times[0] == 0 and math.isclose(times[-1], 42e-12), "incomplete oracle trace")

    def at(t):
        i = min(max(1, bisect.bisect_left(times, t)), len(times) - 1)
        u = (t-times[i-1]) / (times[i]-times[i-1])
        return volts[i-1] + u*(volts[i]-volts[i-1])

    def verify(samples, label):
        errors = [abs(v - at(t)) for t, v in samples]
        require(errors and all(math.isfinite(e) for e in errors), f"{label}: missing or nonfinite samples")
        print(f"{label} ({len(errors)} samples) max error {max(errors):.6g} V")
        require(max(errors) < 1e-4, f"{label}: error exceeds voltage tolerance: {max(errors)} V")

    verify([tuple(map(float, row.split())) for row in Path("samples").read_text().splitlines()], "pad")
    sensed = [(t*1e-12, 0.125 + struct.unpack(">d", bytes.fromhex(bits))[0])
              for t, d, port, bits in events if d == "a2d_real" and port == "sense"]
    require(len(sensed) > 8, f"too few readback events: {len(sensed)}")
    verify(sensed, "differential readback")


if __name__ == "__main__":
    main()
