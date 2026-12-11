"""Regenerate mtl-lna.tsv with ngspice-47 and the ZAMS_OSDI_DIR SG13G2 bundle.

Symmetric pi sections use coupled inductors and physical capacitor branches.
Equal-capacitance series RC branches are placed at midpoint log frequencies.
Refine both the spatial mesh and Debye quadrature and check all four S entries.

Pass --zams /path/to/zams to check the full PDK corner and CLI worker counts.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import subprocess
import tempfile

here = Path(__file__).resolve().parent
bundle = Path(os.environ["ZAMS_OSDI_DIR"]).resolve()
ngspice = bundle / "local/bin/ngspice"
assert "ngspice-47" in subprocess.check_output([ngspice, "--version"], text=True)
fixture = (here / "mtl-lna.sp").read_text()


def ladder(n, poles):
    dx = 0.012 / n
    cards = []

    def nodes(i):
        if i == 0:
            return ("in", "aux")
        if i == n:
            return ("gate", "quiet")
        return (f"a{i}", f"b{i}")

    for i in range(n + 1):
        a, b = nodes(i)
        h = dx / 2 if i in (0, n) else dx
        for j, (u, v, cap, delta) in enumerate([
            (a, "0", 96e-12, 50e-12), (b, "0", 69e-12, 30e-12),
            (a, b, 14e-12, 12e-12),
        ]):
            cards.append(f"C{i}_{j} {u} {v} {h*cap}")
            c = h * delta / poles
            for k in range(poles):
                f = 1e8 * 200 ** ((k + 0.5) / poles)
                tag = f"d{i}_{j}_{k}"
                cards += [f"R{tag} {u} {tag} {1/(math.tau*f*c)}",
                          f"C{tag} {tag} {v} {c}"]
        cards += [f"Rga{i} {a} 0 {1/(h*0.001)}", f"Rgb{i} {b} 0 {1/(h*0.002)}"]
        if i < n:
            for j, (u, v, r, l) in enumerate(zip(nodes(i), nodes(i+1), (15, 24), (280e-9, 370e-9))):
                tag = f"s{i}_{j}"
                cards += [f"R{tag} {u} {tag} {dx*r}", f"L{tag} {tag} {v} {dx*l}"]
            cards.append(f"K{i} Ls{i}_0 Ls{i}_1 {65/math.sqrt(280*370)}")
    return "\n".join(cards)


def solve(directory, base, sections, poles):
    body = base + ladder(sections, poles)
    # Unit incident voltage waves. The opposite port has zero incident wave.
    columns = []
    for port in (0, 1):
        deck = body + f"""
Vin src 0 DC 0.8 AC {2*(1-port)}
Vout load 0 DC 0 AC {2*port}
Rin src in 50
Rout load out 50
.control
pre_osdi {bundle}/osdi/psp103.osdi
set wr_singlescale
set numdgt=16
ac lin 9 1G 3G
wrdata column{port}.dat v(in) v(out)
quit
.endc
.end
"""
        (directory / "oracle.sp").write_text(deck)
        data = directory / f"column{port}.dat"
        data.unlink(missing_ok=True)
        run = subprocess.run([ngspice, "-b", "oracle.sp"], cwd=directory,
                             capture_output=True, text=True)
        if run.returncode or not data.exists():
            raise RuntimeError(run.stdout + run.stderr)
        rows = []
        for row in data.read_text().splitlines():
            f, x, y, u, v = map(float, row.split())
            rows.append((f, complex(x, y) - (1-port), complex(u, v) - port))
        assert len(rows) == 9
        columns.append(rows)
    return [(a[0], a[1], b[1], a[2], b[2]) for a, b in zip(*columns)]


def converged(directory, base):
    previous = None
    for n, poles in [(32, 16), (64, 32), (128, 64)]:
        fine = solve(directory, base, n, poles)
        if previous is not None:
            change = max(abs(x-y) for a, b in zip(previous, fine)
                         for x, y in zip(a[1:], b[1:]))
            print(f"{n} sections, {poles} poles: max |change in S| = {change:.3g}")
        previous = fine
    assert change < 2e-4
    return fine


def full_corner(directory, zams):
    deck = (here.parents[3] / "zams-cli/tests/sp/sg13g2_lna.sp").read_text()
    circuit = deck.replace("bundle/", f"{bundle}/").replace("Xamp drain in", "Xamp drain gate")
    feed = fixture[fixture.index("Ra aux"):]
    path = directory / "mtl.sp"
    path.write_text(circuit.replace(".sp lin 3", feed + ".sp lin 9"))
    cli = [zams, "sp", "--netlist", path, "--osdi", bundle / "osdi/psp103.osdi"]
    serial, parallel = [subprocess.check_output(cli + ["--threads", str(n)]) for n in (1, 20)]
    assert serial == parallel
    rows = list(csv.DictReader(serial.decode().splitlines()))
    base = "\n".join(s for s in circuit.splitlines()
                     if not s.startswith(("P1", "P2", ".sp", ".end")))
    reference = converged(directory, base + "\n" + feed.split("Ofeed")[0])
    assert [float(r["frequency_hz"]) for r in rows] == [r[0] for r in reference]
    worst = max(abs(complex(float(r[f"s{i}_re"]), float(r[f"s{i}_im"])) - z)
                for r, point in zip(rows, reference)
                for i, z in zip((11, 12, 21, 22), point[1:]))
    print(f"SG13G2 full TT corner: max |dS| = {worst:.3g}")
    assert worst <= 1e-3


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zams", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        base = fixture.split("Ofeed")[0].replace(".include oracle", f".include {bundle}/oracle")
        fine = converged(Path(tmp), base)
        if args.zams:
            full_corner(Path(tmp), args.zams.resolve())
    with (here / "mtl-lna.tsv").open("w") as out:
        print("Hz S11.re S11.im S12.re S12.im S21.re S21.im S22.re S22.im", file=out)
        for f, *values in fine:
            print(f, *(f"{part:.16e}" for z in values for part in (z.real, z.imag)), file=out)
