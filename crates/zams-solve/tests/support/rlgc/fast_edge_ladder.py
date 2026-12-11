"""Regenerate fast_edge_ladder.tsv with Python 3 (standard library only)."""
import cmath
import math
from pathlib import Path

# Periodic 1 V trapezoid with 100 ps edges starting at 0 and 2 ns.
# The 64 ns period leaves over twelve flight times for the matched loads
# to absorb the pulse. Output times are on a 5 ps grid.
period = 64e-9
bins = 12_800
rise = 100e-12
width = 2e-9
r, l, c = 10., 250e-9, 100e-12
load = source = 50.
ticks = set(range(0, 4001, 100))
for corner in (0, 400, 1000, 1400, 2000, 2400, 3000, 3400):
    ticks.update(range(max(0, corner - 4), corner + 25))
ticks = sorted(ticks)
roots = [cmath.exp(2j * math.pi * k / bins) for k in range(bins)]


def ladder(cells, harmonics, g):
    near, far = [0j] * bins, [0j] * bins
    for k in range(harmonics + 1):
        s = 2j * math.pi * k / period
        if k:
            drive = 2 * (1 - cmath.exp(-s * rise)) * (1 - cmath.exp(-s * width))
            drive /= period * rise * s**2
        else:
            drive = width / period
        # One physical pi cell: half shunt Y/2, series Z, half shunt Y/2.
        # Diagonalize its ABCD matrix to raise it to the integer power N.
        z, y = (r + s * l) / cells, (g + s * c) / cells
        if y == 0:
            # With zero shunt loss the entire DC ladder is a series resistor.
            current = drive / (source + r + load)
            near[0] += (r + load) * current
            far[0] += load * current
            continue
        theta = 2 * cmath.asinh(cmath.sqrt(z * y) / 2)
        zc = cmath.sqrt(z / (y * (1 + z * y / 4)))
        a = cmath.cosh(cells * theta)
        b = zc * cmath.sinh(cells * theta)
        cc = cmath.sinh(cells * theta) / zc
        vout = drive / (a + b / load + source * (cc + a / load))
        near[k % bins] += (a + b / load) * vout
        far[k % bins] += vout
    return [sum((coef * roots[(j * tick) % bins]).real for j, coef in enumerate(port))
            for tick in ticks for port in (near, far)]


def rich(coarse, fine):
    return [b + (b - a) / 3 for a, b in zip(coarse, fine)]


def difference(a, b):
    return max(abs(x - y) for x, y in zip(a, b))


def converged(g):
    # Resolve both the ladder dispersion at the wavefront and the Fourier
    # truncation of the PWL corners independently of the solver under test.
    n, h = 2**24, 2**19
    coarse, fine, finest = [ladder(m, h, g) for m in (n, 2*n, 4*n)]
    reference = rich(fine, finest)
    space = difference(reference, rich(coarse, fine))
    band = difference(finest, ladder(4*n, h//2, g))
    print(f"G={g}: Richardson refinement {space:.3e} V, harmonic refinement {band:.3e} V")
    assert max(space, band) < 1e-4 * max(reference)
    return reference


if __name__ == "__main__":
    resistor, leaky = converged(0.), converged(0.001)
    with Path(__file__).with_name("fast_edge_ladder.tsv").open("w") as out:
        print("time_ps\tnear_G0_V\tfar_G0_V\tnear_G1m_V\tfar_G1m_V", file=out)
        for i, tick in enumerate(ticks):
            values = resistor[2*i:2*i+2] + leaky[2*i:2*i+2]
            print(5 * tick, *(f"{v:.12e}" for v in values), sep="\t", file=out)
