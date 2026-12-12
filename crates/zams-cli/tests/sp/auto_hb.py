"""End-to-end SG13G2 LC oscillator spectrum against a settled ngspice-47 transient."""
import bisect
import cmath
import csv
import io
import math
import os
import subprocess
import sys
from pathlib import Path


def reference(path):
    # Interpolate the nonuniform transient onto one complete, rising-to-rising
    # period. Cubic interpolation keeps the small upper harmonics resolved.
    t, v = zip(*(map(float, row.split()) for row in path.read_text().splitlines()))

    def voltage(time):
        i = min(max(1, bisect.bisect_right(t, time) - 1), len(t) - 3)
        points = range(i - 1, i + 3)
        return sum(v[j] * math.prod((time - t[k]) / (t[j] - t[k])
                                    for k in points if j != k) for j in points)

    hits = []
    for i in range(1, len(t) - 2):
        if v[i] < 0.6 <= v[i + 1]:
            lo, hi = t[i:i + 2]
            for _ in range(32):
                mid = (lo + hi) / 2
                if voltage(mid) < 0.6:
                    lo = mid
                else:
                    hi = mid
            hits.append((lo + hi) / 2)
    assert len(hits) >= 9
    period = (hits[-1] - hits[-9]) / 8
    assert abs((hits[-1] - hits[-5]) / (4 * period) - 1) < 1e-8
    n = 4096
    samples = [voltage(hits[-1] - period + period * i / n) for i in range(n)]
    bins = [2 / n * abs(sum(v * cmath.exp(-1j * math.tau * h * i / n)
                            for i, v in enumerate(samples))) for h in range(1, 32)]
    return 1 / period, bins


def main(cli, bundle):
    template = (Path(__file__).parent.parent / 'analysis/lc_vco.sp.in').read_text()
    # The loaded tank has a smooth orbit resolved through harmonic 31.
    lib = bundle / 'osdi/psp103.osdi'
    deck = (template.replace('@MODEL@', str(bundle / 'oracle/models/ihp_sg13g2_lv_flat_tt.mod'))
            .replace('@OSDI@', str(lib)).replace('@VCTRL@', '1.8')
            .replace('Rloss x y 12k', 'Rloss x y 1500'))
    controls = 'set numdgt=16\ntran 0.05p 20n 18n 0.05p\nwrdata ref.dat v(x)\nquit'
    Path('ref.sp').write_text(deck.replace('@CONTROL@', controls))
    run = subprocess.run([bundle / 'bin/ngspice', '-b', 'ref.sp'], capture_output=True,
                         env=dict(os.environ, TMPDIR=os.getcwd()), text=True, check=True)
    assert 'ngspice-47' in run.stdout and 'aborted' not in run.stdout + run.stderr
    hz, magnitudes = reference(Path('ref.dat'))
    Path('hb.sp').write_text('\n'.join(line for line in deck.replace('@CONTROL@', '').splitlines()
                                      if not line.startswith(('Ikick ', 'pre_osdi '))))
    cmd = [cli, 'hb', '--netlist', 'hb.sp', '--osdi', lib, '--autonomous',
           '--probe', 'v(x)', '--fund', '7g', '--harmonics', '31', '--cross-check']
    def solve(workers):
        out = subprocess.run(cmd + ['--threads', str(workers)], capture_output=True, text=True)
        assert out.returncode == 0, out.stderr
        assert 'shooting_f0_hz=' in out.stderr and 'floquet_transverse_radius=' in out.stderr
        return out

    serial, parallel = solve(1), solve(20)
    assert serial.stdout == parallel.stdout and serial.stderr == parallel.stderr
    devices = [line for line in Path('hb.sp').read_text().splitlines()[1:]
               if not line.startswith(('.control', '.end', '.tran'))]
    scs = ['simulator lang=spectre', 'simulator lang=spice', *devices, 'simulator lang=spectre',
           'parameters biasFreq=7G order=31', 'osc hb oscprobe=v(x) fundfreqs=[biasFreq] maxharms=[order]']
    Path('vco.scs').write_text('\n'.join(scs))
    card = subprocess.run([cli, 'hb', '--netlist', 'vco.scs', '--osdi', lib],
                          capture_output=True, text=True)
    assert card.returncode == 0, card.stderr
    assert card.stdout == serial.stdout
    rows = list(csv.DictReader(io.StringIO(serial.stdout)))
    assert len(rows) == 32 and float(rows[1]['phase_deg']) == 0
    f_err = abs(float(rows[1]['fundamental_hz']) / hz - 1)
    a_err = abs(float(rows[1]['amplitude']) / magnitudes[0] - 1)
    assert f_err <= 0.001 and a_err <= 0.01, (f_err, a_err)
    errors = [abs(20 * math.log10(float(row['amplitude']) / ref))
              for row, ref in zip(rows[2:], magnitudes[1:])]
    assert max(errors) <= 0.5, errors
    print(f'ngspice-47 df/f={f_err:.3e} dA1/A1={a_err:.3e} max dB(H2:H31)={max(errors):.4f}')
    print(serial.stderr.strip())


if __name__ == '__main__':
    main(sys.argv[1], Path(sys.argv[2]))
