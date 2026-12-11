"""Run the 0 to 1.2 V power-up and a closed-loop KT5 PSP103 SAR conversion."""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
VARIANTS = [
    ('clean', '', '', '0'),
    ('split_latch', 'pins.sample({short_en,trial,clk,sample}, 1, second_latch);', '', '0'),
    ('early_release', '', 'release_ok = first;', '0'),
    ('unreset_trim', '', '', 'first && cfg[0]'),
]


def gate(binary, bundle):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        # Norton supply ramp with the same 100 milliohm source impedance as KT5.
        deck = (HERE.parent / 'rerun/sar.sp.in').read_text().replace('@BUNDLE@', str(bundle))
        deck = deck.replace('@STOP@', '108000').replace(
            'Ivdd 0 vdd 12', 'Ivdd 0 vdd PWL(0 0 1n 12)')
        deck = deck.replace('Vref digital_vdd 0 1.2', 'Vref digital_vdd 0 PWL(0 0 1n 1.2)')
        deck = deck.replace('Iin 0 vin 0.74', 'Iin 0 vin PWL(0 0 1n 0.74)')
        deck = deck.replace('.control', 'Sshort vdd 0 short_en 0 sw_trim\n'
                            '.model sw_trim SW(Ron=0.5 Roff=1e12 Vt=0.6 Vh=0.05)\n.control')
        (work / 'por.sp').write_text(deck)
        for variant, latch, release, short in VARIANTS:
            body = (HERE / 'por.sv.in').read_text().replace('@LATCH@', latch)
            (work / 'por.sv').write_text(body.replace('@RELEASE@', release).replace('@SHORT@', short))
            cmd = [binary, 'symbolic-x', '--netlist', work / 'por.sp', '--sv', work / 'por.sv',
                   '--rail', 'digital_vdd', '--inputs', ','.join(['sample', 'clk'] +
                   [f'b{i}' for i in range(10)] + ['short_en']), '--initial', '0000000000001',
                   '--bits', '1', '--output', 'cmp', '--threshold', '0.6',
                   '--por', 'vdd', '--por-window', '0.4,0.8']
            run = subprocess.run(cmd, capture_output=True, text=True)
            if run.returncode:
                raise RuntimeError(f'{variant}: {run.stderr}')
            rows = list(csv.DictReader(run.stdout.splitlines()))
            paths = ['00', '01', '10', '11'] if variant == 'split_latch' else ['0', '1']
            assert {(r['assignment'], r['choices'], r['a2d_tick']) for r in rows} == {
                (cfg, path, policy) for cfg in ['0', '1'] for path in paths
                for policy in ['Nearest', 'Floor']}
            for r in rows:
                path = r['choices']
                fail = ((variant == 'split_latch' and path[0] != path[1]) or
                        (variant == 'early_release' and path == '1') or
                        (variant == 'unreset_trim' and r['assignment'] == '1' and path == '1'))
                assert bool(int(r['failed_checks'])) == fail, (variant, r)
                assert 0 < int(r['result']) < 1023, (variant, r)
            print(variant, run.stderr.strip(), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('binary', type=Path)
    bundle = os.environ.get('ZAMS_OSDI_DIR')
    p.add_argument('--bundle', type=Path, default=bundle, required=not bundle)
    args = p.parse_args()
    gate(args.binary.resolve(), args.bundle.resolve())
