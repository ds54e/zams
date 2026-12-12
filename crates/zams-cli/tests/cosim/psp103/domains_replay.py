"""Independent electrical load, pin conductance ramps and live threshold replay."""
import bisect
import csv
import math
from pathlib import Path
import subprocess
import sys

from replay import cross, transitions


def check(bundle):
    ng = bundle / "local/bin/ngspice"
    assert "ngspice-47" in subprocess.check_output([ng, "--version"], text=True).split()
    Path("psp103.osdi").symlink_to(bundle / "osdi/psp103.osdi")
    body = Path("dut.sp").read_text().split(".tran")[0]
    # Known SV stimulus and design values independent of the map reader and event log.
    for pin, rhi, levels, pull in [("a", 60, [0, 1, 0, 1], "sl"),
                                   ("ab", 100, [1, 0, 1, 0], "vl")]:
        body += f"C{pin} {pin} sl 10f\nR{pin} {pin} {pull} 4000\n"
        for up, rail in [(True, "vl"), (False, "sl")]:
            old = 0 if up else 1e-9
            points = [f"0 {old}"]
            for ps, level in zip([0, 200, 530, 1000], levels):
                new = level/rhi if up else (1-level)/80
                if new != old:
                    rise = (new > old) == up
                    if ps:
                        points.append(f"{ps}p {old}")
                    points.append(f"{ps + (12 if rise else 5)}p {new}")
                    old = new
            ctl = f"g{pin}{rail}"
            body += f"V{ctl} {ctl} 0 PWL({' '.join(points)})\n"
            body += f"B{ctl} {pin} {rail} I=v({ctl})*v({pin},{rail})\n"
    nodes = ["a", "ab", "q", "vh", "vl", "sh", "sl", "supply"]
    probes = " ".join(f"v({n})" for n in nodes)
    Path("oracle.sp").write_text(body + f"""
.control
pre_osdi ./psp103.osdi
set numdgt=17
set wr_singlescale
tran 0.05p 1300p 0 0.05p
wrdata oracle.dat {probes} i(vcore) i(vio)
quit
.endc
.end
""")
    subprocess.run([ng, "-b", "oracle.sp"], check=True, stdout=subprocess.DEVNULL)
    data = [list(map(float, s.split())) for s in Path("oracle.dat").read_text().splitlines()]
    times, *columns = zip(*data)
    assert times[0] == 0 and math.isclose(times[-1], 1300e-12)
    volts = dict(zip(nodes, columns))
    measured = dict(line.split(" = ") for line in Path("power.txt").read_text().splitlines())
    for name, p, n, current in [("core", "vl", "sl", columns[-2]),
                                 ("io", "vh", "sh", columns[-1])]:
        def integrate(values):
            return sum(0.5*(a+b)*(v-u) for a, b, u, v in
                       zip(values, values[1:], times, times[1:]))
        charge = -integrate(current)
        energy = -integrate([(v-r)*i for v, r, i in zip(volts[p], volts[n], current)])
        for label, ref in [(f"rail_{name}_charge_c", charge), (f"rail_{name}_energy_j", energy),
                           (f"rail_{name}_avg_power_w", energy/times[-1]), (f"{name}_work", energy)]:
            actual = float(measured[label])
            print(f"{label}: cosim {actual:.9e}, ngspice {ref:.9e}")
            assert math.isclose(actual, ref, rel_tol=0.005), label
    span = [v-s for v, s in zip(volts["vh"], volts["sh"])]
    print(f"LDO rail span {min(span):.6f}..{max(span):.6f} V")
    assert max(span) - min(span) > 0.04
    edges = cross([(t, q-s, rail) for t, q, s, rail in zip(times, volts["q"], volts["sh"], span)], 0.3, 0.7)
    actual = [(t, v) for t, d, p, v in transitions(Path("cosim.events")) if d == "a2d"]
    assert [v for t, v in edges] == [v for t, v in actual] == ["1", "0", "1", "0"]
    worst = max(abs(t-u) for (t, _), (u, _) in zip(actual, edges))
    print(f"level-shifter max edge error {worst:.6f} ps")
    assert worst <= 1
    with Path("samples.csv").open() as f:
        samples = list(csv.DictReader(f))
    assert len(samples) == 1301
    for node, vec in volts.items():
        errors = []
        for sample in samples:
            t = float(sample["time_s"])
            i = max(1, min(len(times)-1, bisect.bisect_left(times, t)))
            u = (t-times[i-1]) / (times[i]-times[i-1])
            errors.append(float(sample[f"v({node})"]) - (vec[i-1] + u*(vec[i]-vec[i-1])))
        rms = math.sqrt(sum(e*e for e in errors)/len(errors))
        print(f"{node} RMS {rms*1000:.6f} mV")
        assert rms < 0.002, node


if __name__ == "__main__":
    check(Path(sys.argv[1]))
