"""Run with python3 tests/support/solver_cli.py /path/to/zams after building zams-cli."""

import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def check_accuracy(binary, directory):
    """Exercise solver results through the deck reader and a real ZWF recording."""
    def run(*args):
        result = subprocess.run([binary, *args], cwd=directory, capture_output=True, text=True)
        assert result.returncode == 0, (args, result.stderr)
        return result.stdout

    def solve(command, deck, *args):
        name = "test.scs" if deck.startswith("simulator") else "test.sp"
        (directory / name).write_text(deck + "\n")
        one, twenty = (run(command, "--netlist", name, "--threads", n, *args)
                       for n in ("1", "20"))
        assert one == twenty
        return one.splitlines()

    hb = """simulator lang=spectre
drive (in 0) vsource type=sine ampl=0.2 freq=1M
r (in out) resistor r=1k
c (out 0) capacitor c=10p
tone hb fund=1M harms=3
n (out 0) hbnoise values=[0 500k]"""
    for limit in ("", " maxsideband=0", " maxsideband=3"):
        rows = list(csv.DictReader(solve("hb", hb + limit)))
        assert [float(row["frequency_hz"]) for row in rows] == [0., 5e5]
        for row in rows:
            wc = math.tau * float(row["frequency_hz"]) * 1e-8
            expected = 4 * 1.380649e-23 * 300.15 * 1e3 / (1 + wc**2)
            assert math.isclose(float(row["output_psd"]), expected, rel_tol=1e-11)

    mock = Path(__file__).resolve().parents[3] / "zams-osdi/tests/osdi_mock/mock_time_charge.c"
    subprocess.run(["cc", "-shared", "-fPIC", mock, "-lm", "-o", "load.osdi"],
                   cwd=directory, check=True)
    device = """resistor
pre_osdi load.osdi
Nload out 0 load
.model load resistor resistance=1k"""
    dc = solve("dc", device + " scale={300u/100u}\nVin out 0 0.1\n.end", "--probe", "i(vin)")
    assert math.isclose(float(dc[1]), -300e-6, rel_tol=1e-14)

    tran = device + "\n.tran 10m 4 0 10m\n.end"
    trace = solve("sim", tran, "--probe", "V(OUT)")
    assert trace == solve("sim", tran, "--probe", "V(OUT)", "--tral", "off")
    assert abs(float(trace[-1].split(",")[-1]) + 0.012) < 1e-6

    for bias, fraction in [(-1, 1), (0, 0.75), (1, 1)]:
        rc = f"""simulator lang=spectre
drive (in 0) vsource dc={bias} mag=1
r (in g) resistor r=1k
model dev mos1 type=n vth=.45 phi=.6 tox=10n cgso=0 cgdo=0 cgbo=0 cj=0
fet (0 g 0 0) dev w=1m l=10u
run ac freq=10M"""
        mag = float(solve("ac", rc, "--probe", "v(g)")[1].split(",")[3])
        expected = 1 / math.hypot(1, math.tau * 1e7 * 1e3 * fraction * 3.45314379969e-11)
        assert math.isclose(mag, expected, rel_tol=1e-11)

    ramp = "recorded ramp\nV1 out 0 PWL(0 0 1u 1)\n.tran 10n 1u\n.end"
    solve("sim", ramp, "--probe", "v(out)", "--wave-out", "ramp.zwf")
    for args in [
        ("wave", "zoom", "--wave-in", "ramp.zwf", "--start", "0", "--end", "1e-6"),
        ("wave", "find", "ramp.zwf", "--cross", "0.5"),
        ("wave", "query", "ramp.zwf"),
        ("wave", "export", "ramp.zwf", "--format", "csv"),
    ]:
        reference = run(*args, "--probe", "v(out)")
        assert reference and run(*args, "--probe", "V(OUT)") == reference


def check(binary, directory):
    def run(deck, command, *args, error=None):
        (directory / "test.sp").write_text(deck + "\n.end\n")
        result = subprocess.run(
            [binary, command, "--netlist", "test.sp", *args],
            cwd=directory, capture_output=True, text=True,
        )
        if error:
            assert result.returncode and error in result.stderr, result
        else:
            assert result.returncode == 0, result.stderr
        return result

    def measurements(result):
        return {k: float(v) for row in result.stderr.splitlines() if " = " in row
                for k, v in [row.split(" = ")]}

    def transient(deck, *args, restart=False):
        results = []
        for n in ("1", "20"):
            flags = (*args, "--threads", n)
            state = directory / f"flight-{n}.chk"
            save = ("--save-at", "2.8ns", "--save-state", state) if restart else ()
            cold = run(deck, "sim", *flags, *save)
            if restart:
                warm = run(deck, "sim", *flags, "--restart", state)
                assert measurements(cold) == measurements(warm)
                assert cold.stdout.endswith(warm.stdout.split("\n", 1)[1])
                state.unlink()
            results.append((cold.stdout, measurements(cold)))
        assert results[0] == results[1]
        return results[0][1]

    constant = "bias\n.param stop=10u\nV1 out 0 1\n.tran 1u {}\n.meas tran last find v(out) at={}"
    for stop in ("10u", "1e-5", "{stop}"):
        for at in ("10u", "1e-5"):
            assert transient(constant.format(stop, at))["last"] == 1
    run(constant.format("10u", "1.0000000000000003e-5"), "sim", error="did not resolve")

    ramp = """ramp
V1 p 0 pulse(0 1 2u 8u 1u 1u 20u)
C1 p 0 1n
.tran 1u 10u
.meas tran last find i(V1) at=10u"""
    assert abs(transient(ramp)["last"] + 125e-6) < 1e-15

    # TSTART clips the measurement window, including an explicit FROM=0.
    # Check the ramp separately with output starting at zero.
    delayed = """delayed output
.param start=1.75n seed=2m
V1 in 0 PWL(0 0 1n 1 5n 1)
R1 in out 1k
L1 out 0 1u IC={-seed}
.meas tran low min v(in)
.meas tran mean avg v(in)
.meas tran early min v(in) from=0
.meas tran full avg v(in) from=0
.tran .5n 5n {start}"""
    values = transient(delayed, "--probe", "i(l1)")
    assert values["low"] == values["mean"] == 1
    assert values["early"] == values["full"] == 1
    values = transient(delayed.replace("{start}", "0"), "--probe", "i(l1)")
    assert values["early"] == 0 and abs(values["full"] - 0.9) < 1e-14

    def dc(options, follower, node):
        deck = f"""diode
{options}
V1 monitor 0 {{temp}}
I1 0 out 1m
D1 out 0 dx
.model dx d(is=1e-14)
{follower}"""
        rows = run(deck, "dc", "--probe", f"v({node})").stdout.splitlines()[1:]
        return [float(row.split(",")[-1]) for row in rows]

    reference = {t: dc(f".temp {t}", "", "out")[0] for t in (20, 30, 40, 60)}
    for options, expected in [
        (".temp 40\n.options temp=60", [40]),
        (".options temp=60\n.temp 40", [40]),
        (".temp 10\n.option temp=20\n.temp 30\n.options temp=40 tnom=27 TEMP = 50 + 10", [30]),
        (".step param x list 3 5\n.temp 20\n.option temp={10*x+10}", [20, 20]),
        (".temp 60 40\n.option temp=20", [60, 40]),
    ]:
        for follower in ("", "E1 other 0 monitor 0 1"):
            assert dc(options, follower, "monitor") == expected
            assert dc(options, follower, "out") == [reference[t] for t in expected]

    # A temperature list must be the only active .temp card.
    run("diode\n.temp 30\n.temp 60 40\n.option temp=20\nV1 monitor 0 {temp}",
        "dc", "--probe", "v(monitor)", error="duplicate sweep axis temp")

    ring = "modulated ring\nVclk clk 0 SIN(0 1 1meg)\n"
    for a, b in zip("abc", "bca"):
        ring += f"B{a} 0 {a} I=0.003*V(clk)*V({a})\nR{a} {a} 0 1k\nC{a} {a} 0 1n\nRr{a} {a} {b} 2k\n"
    ring += ".tran 5n 10u"
    ring = ring.replace("Ra a 0", "Vprobe a tap 0\nRa tap 0")
    periodic = ("--periodic", "--probe", "Vprobe", "--start", "1000")
    for command, args in [("stb", periodic), ("pss", ("--probe", "v(a)"))]:
        rejected = run(ring, command, *args, "--period", "0.5u", error="forcing does not repeat")
        assert not rejected.stdout
        run(ring, command, *args, "--period", "1u")
    for cycles in (1, 2, 0.5):
        deck = ring if cycles >= 1 else ring.replace("SIN(0 1 1meg)", "0")
        rows = run(deck, "stb", *periodic, "--period", f"{cycles}u").stdout.splitlines()
        leading = next(row for row in rows if "floquet_multiplier" in row)
        assert abs(float(leading.split(",")[4]) - math.exp(-cycles)) < 1e-5

    for count in (0, 10, 200):
        line = "T1 tx 0 rx 0 z0=50 td=2n"
        if count:
            line = 'Y1 tx 0 rx 0 nport file="line.s2p"'
            with (directory / "line.s2p").open("w") as data:
                print("# Hz S RI R 50", file=data)
                for i in range(count + 1):
                    hz = i * 1e9 / count
                    phase = -math.tau * hz * 2e-9
                    pair = (math.cos(phase), math.sin(phase))
                    print(hz, 0, 0, *pair, *pair, 0, 0, file=data)
        for step in ("10p", "0.5p"):
            deck = f"""matched through
V1 rail 0 1
Vgate gate 0 pwl(0 0 1.8n 1)
S1 rail tx gate 0 sm
.model sm sw(ron=50 roff=1e15 vt=0.5 vh=0)
{line}
R1 rx 0 50
.tran {step} 3.3n 0 {step}
.meas tran peak max v(rx)
.meas tran arrival when v(rx)=0.25 rise=1"""
            measured = transient(deck, "--probe", "v(rx)", restart=True)
            assert measured["peak"] == 0.5 and abs(measured["arrival"] - 2.9e-9) < 1e-21
            soa = json.loads(run(deck, "sim", "--soa", "--probe", "v(rx)", "--limit", "0.52").stdout)
            assert soa["peak_abs"] == 0.5 and soa["violated"] is False


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check_accuracy(Path(sys.argv[1]).resolve(), Path(tmp))
        check(Path(sys.argv[1]).resolve(), Path(tmp))
