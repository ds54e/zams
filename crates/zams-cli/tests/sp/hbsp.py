"""Exercise the CLI basis, compare cold blocks to zams sp, and demodulate each pumped column."""
import cmath
import csv
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
from cli_report import run_report

zams, case = sys.argv[1:3]
fund = 1_000_000
ports = (1, 2)
names = ("pin", "pout")


def run(mode, *args):
    return run_report([zams, mode, "--netlist", "dut.sp", *args], capture_output=True, check=True, text=True).stdout


def deterministic(*args):
    serial = run("hb", "--sp", *args, "--threads", "1")
    assert serial == run("hb", "--sp", *args, "--threads", "20")
    return serial


def read_table(text, offsets, bands, z0, fmt="csv"):
    if fmt == "csv":
        rows = list(csv.DictReader(text.splitlines()))
    else:
        doc = json.loads(text)
        rows = [dict(zip(doc["columns"], fields, strict=True)) for fields in doc["rows"]]
    axis = list(itertools.product(bands, ports))
    matrices = []
    assert len(rows) == len(offsets) * len(axis)**2
    it = iter(rows)
    for offset in offsets:
        matrix = {}
        for output, incident in itertools.product(axis, repeat=2):
            row = next(it)
            assert float(row["pump_hz"]) == fund and float(row["offset_hz"]) == offset
            for prefix, (m, p) in [("output_", output), ("input_", incident)]:
                signed = m*fund + offset
                assert int(row[prefix+"sideband"]) == m
                assert int(row[prefix+"port"]) == p
                assert row[prefix+"port_name"] == names[p-1]
                assert float(row[prefix+"z0_ohm"]) == z0[p-1]
                assert float(row[prefix+"signed_hz"]) == signed
                assert float(row[prefix+"hz"]) == abs(signed)
                conj = m < 0
                if fmt == "json":
                    assert row[prefix+"conjugated"] is conj
                else:
                    assert row[prefix+"conjugated"] == str(conj).lower()
            matrix[output, incident] = complex(float(row["real"]), float(row["imag"]))
        matrices.append(matrix)
    return matrices


def deck(body, z0, k):
    Path("dut.sp").write_text("HBSP circuit\n" + body +
        f"Pout b 0 port=2 z0={z0[1]}\nPin a 0 port=1 z0={z0[0]}\n.hb {fund} {k}\n.end\n")


def cold():
    z0 = (35, 70)
    body = "Idrive a 0 SIN(0 1u 1meg)\nRlink a b 40\nRa a 0 80\nCb b 0 2n\nGamp b 0 a 0 0.01\n"
    deck(body, z0, 3)
    offsets, bands = [220_000, 125_000, 220_000], [2, -1, 0, 1]
    args = ["--sidebands", "2,-1,0,+1", "--offsets", "220k,125k,220k"]
    matrices = read_table(deterministic(*args), offsets, bands, z0)
    assert read_table(deterministic(*args, "--json"), offsets, bands, z0, "json") == matrices
    assert matrices[0] == matrices[2]
    worst = 0.
    for offset, matrix in zip(offsets, matrices):
        for m in bands:
            signed = m*fund + offset
            row, = csv.DictReader(run("sp", "--start", str(abs(signed))).splitlines())
            for n, p, q in itertools.product(bands, ports, ports):
                expected = 0j
                if m == n:
                    key = f"s{p}{q}"
                    expected = complex(float(row[key+"_re"]), float(row[key+"_im"]))
                    if signed < 0:
                        expected = expected.conjugate()
                error = abs(expected - matrix[(m, p), (n, q)])
                assert error <= 1e-9, (offset, m, n, p, q, error)
                worst = max(worst, error)
    print(f"Cold LTI maximum complex error {worst:.3e}")
    assert deterministic() == deterministic("--offsets", "250k", "--sidebands", "+1,-1")

    # Exercise the exceptional two-port ordering on a nonreciprocal network.
    deck(body, (50, 50), 3)
    table = deterministic("--offsets", "125k", "--sidebands", "0", "--touchstone", "cold.s2p")
    matrix, = read_table(table, [125_000], [0], (50, 50))
    check_touchstone("cold.s2p", [125_000], [0], [matrix])


def check_touchstone(file, offsets, bands, matrices):
    axis = list(itertools.product(bands, ports))
    lines = Path(file).read_text().splitlines()
    assert lines.pop(0) == f"! zams hbsp pump_hz={fund} axis=offset_hz signed_hz=sideband*pump_hz+offset_hz"
    for i, (m, p) in enumerate(axis, 1):
        assert lines.pop(0) == (f"! zams hbsp basis={i} port={p} name={names[p-1]} "
                                f"sideband={m} conjugated={str(m < 0).lower()}")
    assert lines.pop(0) == "# HZ S RI R 50"
    fields = iter(map(float, " ".join(lines).split()))
    for offset, matrix in zip(offsets, matrices):
        assert next(fields) == offset
        for i, j in itertools.product(axis, repeat=2):
            entry = complex(next(fields), next(fields))
            assert entry == matrix[(j, i) if len(axis) == 2 else (i, j)]
    assert next(fields, None) is None


# Both transconductances vary with the pump. Their distinct linear and quadratic
# terms mix IF/RF and image/RF with different gains in the two port directions.
mixer_body = """Vlo lo 0 SIN(0 1 1meg 0 0 33)
Ra a 0 90
Rb b 0 140
Ca a 0 2n
Cb b 0 1n
Bf b 0 I=(v(a)+0.05)*(0.010*v(lo)+0.005*v(lo)*v(lo))
Br a 0 I=v(b)*(0.003*v(lo)-0.001*v(lo)*v(lo))
"""


def transient(ng, offset, incident, axis, amplitude):
    n, q = incident
    fin = abs(n * fund + offset)
    # Perturb parallel copies by +/-epsilon on the same adaptive time mesh.
    # A physical source with cosine phase phi has phase -phi on a negative band.
    phi = 37.
    stage = "HBSP phase reference\n.subckt mixer a b\n" + mixer_body + ".ends\n"
    for sign, suffix in [(1, "p"), (-1, "m")]:
        stage += f"X{suffix} a{suffix} b{suffix} mixer\n"
        for p, node in zip(ports, "ab"):
            source = f"SIN(0 {sign*amplitude} {fin} 0 0 {90+phi})" if p == q else "0"
            stage += f"Vs{p}{suffix} s{p}{suffix} 0 {source}\nR{p}{suffix} s{p}{suffix} {node}{suffix} 50\n"
    # Offset = pump/8. Measure one full beat after settling for a full beat.
    samples = 32768
    dt = 1 / (offset*samples)
    data = Path("diff.dat")
    data.unlink(missing_ok=True)
    Path("reference.sp").write_text(stage + f""".option reltol=1e-9 vntol=1e-12 abstol=1e-15
.control
set wr_singlescale
set numdgt=17
tran {dt} {2/offset} {1/offset} {dt}
let da = v(ap) - v(am)
let db = v(bp) - v(bm)
linearize da db
wrdata {data} da db
quit
.endc
.end
""")
    proc = subprocess.run([ng, "-b", "reference.sp"], capture_output=True, text=True)
    assert proc.returncode == 0 and data.exists(), proc.stdout + proc.stderr
    rows = [tuple(map(float, line.split())) for line in data.read_text().splitlines()]
    assert samples <= len(rows) <= samples+1
    rows = rows[:samples]
    assert all(abs(t-(1/offset+i*dt)) < dt*1e-5 for i, (t, _, _) in enumerate(rows))
    # With equal Z0, b/a = 2*Vterminal/Vsource - 1 on the excited port/band.
    # Project at signed output Hz and divide by the incident wave in that basis.
    rotation = cmath.exp(1j*math.radians(phi if n >= 0 else -phi))
    result = {}
    for m, p in axis:
        freq = m * fund + offset
        fourier = sum(r[p]*cmath.exp(-1j*math.tau*freq*r[0]) for r in rows) / samples
        result[m, p] = 2*fourier / (amplitude*rotation) - ((m, p) == incident)
    return result


def mixer():
    ng = sys.argv[3] if len(sys.argv) > 3 else None
    if ng:
        assert "ngspice-47" in subprocess.check_output([ng, "--version"], text=True)
    # Captured with transient(..., amplitude=0.001) for checkouts without the oracle bundle.
    with Path(__file__).with_name("hbsp-ngspice47.csv").open() as f:
        captured = {((int(r["input_sideband"]), int(r["input_port"])),
                     (int(r["output_sideband"]), int(r["output_port"]))):
                    complex(float(r["real"]), float(r["imag"])) for r in csv.DictReader(f)}
    deck(mixer_body, (50, 50), 15)
    offsets, bands = [125_000, 200_000], [-1, 0, 1]
    args = ["--offsets", "125k,200k", "--sidebands", "-1,0,+1", "--touchstone", "mixer.s6p"]
    serial = run("hb", "--sp", *args, "--threads", "1")
    network = Path("mixer.s6p").read_bytes()
    assert run("hb", "--sp", *args, "--threads", "20") == serial
    assert network == Path("mixer.s6p").read_bytes()
    matrices = read_table(serial, offsets, bands, (50, 50))
    doc = deterministic(*args[:4], "--json")
    assert read_table(doc, offsets, bands, (50, 50), "json") == matrices
    check_touchstone("mixer.s6p", offsets, bands, matrices)
    axis = list(itertools.product(bands, ports))
    max_db = max_deg = 0.
    for incident in axis:
        if ng:
            large, small = [transient(ng, offsets[0], incident, axis, eps) for eps in (0.002, 0.001)]
        for output in axis:
            ref = captured[incident, output]
            if ng:
                assert abs(small[output]/ref - 1) < 1e-4, (incident, output)
                ref = small[output]
                assert abs(large[output]/ref - 1) < 1e-4, (incident, output, large[output], ref)
            assert abs(ref) > 1e-3
            ratio = matrices[0][output, incident]/ref
            db, deg = 20*math.log10(abs(ratio)), math.degrees(cmath.phase(ratio))
            assert abs(db) < 0.01 and abs(deg) < 0.1, (output, incident, ref, db, deg)
            max_db, max_deg = max(max_db, abs(db)), max(max_deg, abs(deg))
    print(f"36 complex mixer entries: max error {max_db:.6f} dB, {max_deg:.6f} degrees")


{"cold": cold, "mixer": mixer}[case]()
