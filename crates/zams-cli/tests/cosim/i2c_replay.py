"""Cold ngspice replay of the independent participants' raw SDA/SCL intentions."""
import bisect
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

from psp103.replay import cross, transitions


def main():
    bundle = os.environ.get("ZAMS_OSDI_DIR")
    if bundle:
        name = "ngspice.exe" if os.name == "nt" else "ngspice"
        binary = (Path(bundle) / "local/bin" / name).resolve()
        if not binary.is_file():
            sys.exit(f"Missing ngspice in ZAMS_OSDI_DIR at {binary}")
    else:
        binary = shutil.which("ngspice")
        if binary is None:
            if os.environ.get("ZAMS_REQUIRE_NGSPICE") == "1":
                sys.exit("ZAMS_REQUIRE_NGSPICE=1 but ngspice is missing")
            print("Skipping I2C oracle replay because ngspice is missing")
            return
    assert "ngspice-47" in subprocess.check_output([binary, "--version"], text=True).split()

    log = list(transitions(Path(sys.argv[1])))
    structure = json.loads(Path("map.json").read_text())["structure"]
    mapping = structure["settings"] | structure["ports"]
    cards = []
    released = 1 / mapping["rz"]
    for pin in mapping["io"]:
        # Group simultaneous output and OE edits before building this leg.
        states = {}
        for t, direction, name, value in log:
            if direction == "d2a" and name in (pin["out"], pin["oe"]):
                assert t.is_integer() and value in ("0", "1")
                states.setdefault(int(t), {})[name] = value
        state = {}
        old = released
        points = [f"0 {old}"]
        for t, edits in sorted(states.items()):
            state.update(edits)
            active = "0" if pin.get("oe_polarity") == "low" else "1"
            g = 1 / 50 if state[pin["oe"]] == active and state[pin["out"]] == "0" else released
            if g != old:
                if t:
                    points.append(f"{t}p {old}")
                points.append(f"{t*1000+1}f {g}")
                old = g
        name, pad = pin["out"], pin["node"]
        cards += [f"V{name} g{name} 0 PWL({' '.join(points)})",
                  f"B{name} {pad} 0 I=v(g{name})*v({pad})"]

    deck = Path("bus.sp").read_text().split(".tran")[0]
    Path("replay.sp").write_text(deck + "\n".join(cards) + """
.control
set wr_singlescale
set numdgt=17
tran 0.02p 260p 0 0.02p
wrdata analog.dat v(sda) v(scl) v(vdd) i(Vdd)
quit
.endc
.end
""")
    subprocess.run([binary, "-b", "replay.sp"], check=True)
    rows = [tuple(map(float, line.split())) for line in Path("analog.dat").read_text().splitlines()]
    times = [r[0] * 1e12 for r in rows]
    assert math.isclose(times[-1], 260)
    for i, pad in enumerate(("sda", "scl"), 1):
        oracle = cross([(r[0], r[i], r[3]) for r in rows], mapping["low_ratio"], mapping["high_ratio"])
        assert len(oracle) == 5, (pad, oracle)
        for pin in (p for p in mapping["io"] if p["node"] == pad):
            actual = [(t, v) for t, d, p, v in log if d == "a2d" and p == pin["in"]]
            assert [v for _, v in actual] == [v for _, v in oracle], (actual, oracle)
            worst = max(abs(t-u) for (t, _), (u, _) in zip(actual, oracle))
            print(f"{pin['in']} max edge error {worst:.6f} ps")
            assert worst <= 1, (actual, oracle)

    for line in Path("samples").read_text().splitlines():
        ps, data, clock = map(float, line.split())
        i = min(max(1, bisect.bisect_left(times, ps)), len(times) - 1)
        ratio = (ps-times[i-1]) / (times[i]-times[i-1])
        def at(col):
            return rows[i-1][col] + ratio * (rows[i][col] - rows[i-1][col])
        assert abs(at(1)-data) < 0.01 and abs(at(2)-clock) < 0.01, (ps, data, clock, at(1), at(2))
        supplied = (1.2-data)/2000 + (1.2-clock)/2000
        assert abs(supplied + at(4)) < 1e-5, (ps, supplied, at(4))


if __name__ == "__main__":
    main()
