"""Cold ngspice-47 replay of the PSP103 ring, charge pump and loop filter."""
import bisect
import csv
import math
from pathlib import Path
import struct
import subprocess
import sys

from replay import transitions


def check(bundle):
    ng = bundle / "local/bin/ngspice"
    assert "ngspice-47" in subprocess.check_output([ng, "--version"], text=True).split()
    Path("psp103.osdi").symlink_to(bundle / "osdi/psp103.osdi")
    body = Path("dut.sp").read_text().split(".tran")[0]
    events = [(t, d, p, struct.unpack(">d", bytes.fromhex(word))[0])
              for t, d, p, word in transitions(Path("1.events"))]
    feedback = [(t, v) for t, d, p, v in events if d == "a2d_real" and p == "feedback"]
    assert feedback[0][0] == 0 and len(feedback) > 200
    high = False
    rising = []
    for t, v in feedback:
        if v >= 0.6 and not high:
            rising.append(math.ceil(t))
            high = True
        elif v <= 0.4:
            high = False
    for pin in ("up", "down"):
        changes = [(t, v) for t, d, p, v in events if p == pin and d == "d2a_real"]
        assert len(changes) > 20 and changes[0] == (0., 0.)
        asserted = [int(t) for t, v in changes if v > 0]
        assert asserted == (list(range(210, 7001, 420)) if pin == "up" else rising)
        points = ["0 0"]
        previous = 0.
        for t, v in changes[1:]:
            assert t.is_integer() and v in (0., 1.2) and v != previous
            points.extend([f"{int(t)}p {previous}", f"{int(t)*1000 + 1}f {v}"])
            previous = v
        body += f"V{pin} src_{pin} 0 PWL({' '.join(points)})\nR{pin}_rnm src_{pin} {pin} 50\n"
    Path("oracle.sp").write_text(body + """
.control
pre_osdi ./psp103.osdi
set numdgt=17
set wr_singlescale
tran 0.1p 7000p 0 0.1p
wrdata oracle.dat v(y) v(ctrl)
quit
.endc
.end
""")
    subprocess.run([ng, "-b", "oracle.sp"], check=True, stdout=subprocess.DEVNULL)
    rows = [list(map(float, s.split())) for s in Path("oracle.dat").read_text().splitlines()]
    times, vco, ctrl = zip(*rows)
    assert times[0] == 0 and math.isclose(times[-1], 7000e-12)
    assert all(math.isfinite(x) for row in rows for x in row)
    with Path("samples.csv").open() as f:
        samples = list(csv.DictReader(f))
    assert len(samples) == 1401
    def interpolate(values, t):
        i = max(1, min(len(times)-1, bisect.bisect_left(times, t)))
        u = (t-times[i-1]) / (times[i]-times[i-1])
        return values[i-1] + u*(values[i]-values[i-1])

    peak = max(abs(v - interpolate(vco, t * 1e-12)) for t, v in feedback)
    print(f"feedback publications={len(feedback)} max error {peak*1000:.4f} mV")
    assert peak < 0.002
    for name, values in [("y", vco), ("ctrl", ctrl)]:
        errors = []
        for sample in samples:
            t = float(sample["time_s"])
            errors.append(float(sample[f"v({name})"]) - interpolate(values, t))
        rms = math.sqrt(sum(e*e for e in errors)/len(errors))
        print(f"{name} ngspice-47 RMS {rms*1000:.4f} mV")
        assert rms < 0.001, name


if __name__ == "__main__":
    check(Path(sys.argv[1]))
