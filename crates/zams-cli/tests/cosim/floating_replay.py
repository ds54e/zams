"""Replay differential DAC and pump commands as two-terminal ngspice-47 sources."""
from bisect import bisect_left
from math import isclose, isfinite
from pathlib import Path
import struct
import subprocess
import sys

from rnm_replay import coefficients, require, transitions


def main(ng):
    require("ngspice-47" in subprocess.check_output([ng, "--version"], text=True).split(),
            "floating replay requires ngspice-47")
    events = list(transitions(Path("cold.events")))
    cards = []
    for name, ports, initial, slew, stamp, ticks in [
        ("dac", ["dac"], (0.02, 0.005), 8, lambda w: (0.02, w["dac"] / 50), [0, 2, 8, 22]),
        ("pump", ["g", "j"], (0, 0), 4, lambda w: (w["g"], w["j"]), [0, 5, 11, 18]),
    ]:
        edits = {}
        for t, direction, port, bits in events:
            if direction == "d2a_real" and port in ports:
                edits.setdefault(t, {})[port] = struct.unpack(">d", bytes.fromhex(bits))[0]
        require(sorted(edits) == ticks, f"incomplete {name} drive trace")
        knots = coefficients(edits, initial, slew, stamp)
        for col, coeff in enumerate(("g", "j"), 1):
            points = " ".join(f"{k[0]}p {k[col]:.17g}" for k in knots)
            cards.append(f"V{name}{coeff} {name}{coeff} 0 PWL({points})")
        cards.append(f"B{name} p n I=v({name}g)*v(p,n)-v({name}j)")

    body = Path("dut.sp").read_text().split(".tran")[0]
    Path("replay.sp").write_text(body + "\n".join(cards) + """
.control
set wr_singlescale
set numdgt=17
tran 0.002p 40p 0 0.002p
wrdata oracle.dat v(p) v(n) i(vcm)
quit
.endc
.end
""")
    subprocess.run([ng, "-b", "replay.sp"], check=True, stdout=subprocess.DEVNULL)
    times, vp, vn, leakage = zip(*(map(float, s.split()) for s in Path("oracle.dat").read_text().splitlines()))
    require(times[0] == 0 and isclose(times[-1], 40e-12), "incomplete ngspice transient")
    require(all(isfinite(i) and abs(i) < 1e-12 for i in leakage), f"ngspice ground leakage {max(map(abs, leakage))} A")
    samples = [tuple(map(float, row.split())) for row in Path("samples").read_text().splitlines()]
    sensed = [(t*1e-12, struct.unpack(">d", bytes.fromhex(bits))[0])
              for t, direction, port, bits in events if direction == "a2d_real" and port == "sense"]
    require(len(samples) == 41 and len(sensed) >= 4, "incomplete zams transient")
    for label, pairs, reference in [
        ("p", [(t, p) for t, p, n in samples], vp),
        ("n", [(t, n) for t, p, n in samples], vn),
        ("p-n", [(t, p-n) for t, p, n in samples] + sensed, [p-n for p, n in zip(vp, vn)]),
    ]:
        errors = []
        for t, voltage in pairs:
            i = min(max(bisect_left(times, t), 1), len(times)-1)
            u = (t-times[i-1]) / (times[i]-times[i-1])
            expected = reference[i-1] + u*(reference[i]-reference[i-1])
            errors.append(abs(voltage-expected))
        require(all(isfinite(e) and e < 1e-4 for e in errors), f"{label} replay error {max(errors)} V")
        print(f"{label} max error {max(errors):.6g} V over {len(errors)} samples")
    print(f"peak ngspice ground leakage {max(map(abs, leakage)):.6g} A")


if __name__ == "__main__":
    main(sys.argv[1])
