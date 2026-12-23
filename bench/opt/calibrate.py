"""One-time, out-of-search calibration. Redirect stdout to weights.txt."""
import json
from pathlib import Path
from statistics import median
import subprocess
import sys

root = Path(__file__).resolve().parent
for row in (root / 'suite.txt').read_text().splitlines():
    name, analysis, probes, *_ = row.split()
    deck = root / (name + '.sp')
    params = deck.read_text().splitlines()[2].split()[1:]
    names = [p.split('=')[0] for p in params]
    axes = [s for s in names if s not in ('nf','m','nfin')]
    command = [sys.argv[1], 'sens', str(deck), '--design', ','.join(axes),
               '--analysis', analysis, '--start', '2meg' if name == 'filter' else '10meg',
               '--threads', '1', '--profile', '--probe', probes, '--temp','27']
    for p in ['proc=1','rail=1.8'] + params:
        command.extend(['--set',p])
    def measure(extra):
        data = json.loads(subprocess.check_output(command + extra))['payload']
        assert not data['work']['fd'] and not data['fallback']
        return data['nanos']
    pairs = [(measure(['--values']),measure([])) for _ in range(15)]
    plain = median(p[0] for p,g in pairs)
    def ratio(i):
        return median(g[i] for p,g in pairs)/plain
    if analysis == 'tran':
        tape = ratio(0)+ratio(1)
        adjoint = ratio(2)/len(probes.split(';'))
        assert tape > 1
    else:
        tape = 0
        # The DC/AC solver returns bias and adjoints together.
        # Subtract only the measured solve portions. Include elaboration
        # and circuit construction once in the plain-forward price.
        adjoint = median(g[4]-p[4] for p,g in pairs)/plain/len(probes.split(';'))
    assert adjoint > 0
    print(name,plain,1,tape,adjoint,ratio(3)/(2*len(axes)),flush=True)
