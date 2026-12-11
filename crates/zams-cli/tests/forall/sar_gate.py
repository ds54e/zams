"""Compare each 12-bit SV SAR run to an exhaustive, independent resistor-DAC oracle."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
# Five equivalent RTLs, then five leaks: direct, joint condition, digital only,
# drive timing only, and a rare value-dependent digital leak.
VARIANTS = [
    ("", "", ""),
    ("trim = cfg & 16'h003f;", "", ""),
    ("trim = trim ^ (cfg[11:6] & ~cfg[11:6]);", "", ""),
    ("if (cfg[11]) trim = (trim + 3) - 3;", "", ""),
    ("trim = (cfg >> 6) == 0 ? cfg : {cfg[11:6],cfg[5:0]};", "", ""),
    ("trim = trim ^ cfg[6];", "", ""),
    ("if (&cfg[11:6]) trim = trim + 1;", "", ""),
    ("", "", "code[0] = code[0] ^ cfg[9];"),
    ("trim = cfg[4:0];", "if (i == 6 && cfg[10]) #2;", ""),
    ("", "", "if (cfg[11:6] == 37 && code[11]) code = code - 1;"),
]


def brute(cfg, variant):
    trim = cfg % 64
    if variant == 5:
        trim ^= (cfg >> 6) & 1
    if variant == 6 and cfg >> 6 == 63:
        trim = (trim + 1) % 64
    if variant == 8:
        trim %= 32
    # A 1.2 V binary-weighted resistive DAC with one grounded LSB.
    # Perform every conversion independently, including the physical drive times.
    accepted = 0
    tick = 0
    trace = []
    for i in reversed(range(12)):
        trial = accepted + 2**i
        dac = max(0, trial - trim)
        if variant == 8 and i == 6 and cfg & 1024:
            tick += 2
        trace.append((tick, dac))
        tick += 100
        if 1.2 * dac / 4096 < 0.701:
            accepted = trial
    if variant == 7:
        accepted ^= (cfg >> 9) & 1
    if variant == 9 and cfg >> 6 == 37 and accepted >= 2048:
        accepted -= 1
    return tuple(trace), accepted


def check(binary, work, variant, bits):
    sv = (HERE / 'sar.sv.in').read_text()
    for marker, statement in zip(('@TRIM@', '@DELAY@', '@RESULT@'), VARIANTS[variant]):
        sv = sv.replace(marker, statement)
    path = work / f'v{variant}.sv'
    path.write_text(sv)
    cmd = [binary, 'forall', '--sv', path, '--netlist', work / 'sar.sp',
           '--rail', 'vdd', '--inputs', ','.join(f'b{i}' for i in range(12)),
           '--output', 'dac', '--threshold', '0.701', '--bits', str(bits),
           '--independent-mask', hex(((1 << bits) - 1) & ~63), '--max-worlds', '64']
    run = subprocess.run(cmd, capture_output=True, text=True)
    if run.returncode:
        raise RuntimeError(f'variant {variant}: {run.stderr}')
    rows = list(csv.DictReader(run.stdout.splitlines()))
    seen = set()
    by_trace = {}
    by_world = {}
    independent = True
    for row in rows:
        cfg = int(row['assignment'])
        policy = row['a2d_tick']
        pair = cfg, policy
        assert pair not in seen and cfg in range(1 << bits) and policy in ('Nearest', 'Floor')
        seen.add(pair)
        trace, code = brute(cfg, variant)
        assert row['choices'] == '' and int(row['result']) == code, (variant, cfg, row, code)
        world = int(row['analog_world'])
        assert by_trace.setdefault(trace, world) == world
        assert by_world.setdefault(world, trace) == trace
        independent &= (trace, code) == brute(cfg & 63, variant)
    assert len(seen) == 2 * (1 << bits) and len(by_world) <= 64
    assert run.stderr.rstrip().endswith(f' independent={str(independent).lower()}')
    if bits == 12:
        assert independent == (variant < 5)
    print(f'variant {variant}: {run.stderr.strip()}', flush=True)


if __name__ == '__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('binary', type=Path)
    args.add_argument('--bits', type=int, default=12)
    args.add_argument('--jobs', type=int, default=5)
    args = args.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / 'sar.sp').write_text('12-bit resistor DAC\nV1 vdd 0 1.2\n' +
            ''.join(f'R{i} b{i} dac {1e6 * 2**(11-i)}\n' for i in range(12)) +
            'Rterm dac 0 2.048e9\n.tran 20p 1210p\n.end\n')
        with ThreadPoolExecutor(args.jobs) as pool:
            list(pool.map(lambda v: check(args.binary.resolve(), work, v, args.bits), range(10)))
