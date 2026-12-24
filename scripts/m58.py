"""Small-deck regression and paired process timings. Use a fresh output directory."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import statistics
import subprocess
import sys
import time

THREADS = (1, 2, 4, 6, 8, 12, 16, 20)
SKY = 'sky130'
CASES = ('chain1', 'chain1-fast', 'chain10', 'ladder', 'inverter', 'ring', SKY)


def deck(case):
    if case.startswith('chain') or case == 'ladder':
        ladder = case == 'ladder'
        n = 2000 if ladder else 1024
        cap = '10f' if case == 'chain10' else '1f'
        body = 'V1 n0 0 PWL(0 0 100p 1)\n'
        for i in range(1, n + 1):
            body += f'R{i} n{i-1} n{i} 20\nC{i} n{i} 0 {cap}\n'
        # Interior tap also sees signal on the high-capacitance chain.
        body += f'Rload n{n} 0 1meg\n' if ladder else ''
        return body, f'n{n//4}', '10p 2n'
    body = 'Vdd dd 0 1.8\n'
    if case != 'ring':
        body += 'Vin in 0 PULSE(0 1.8 100p 100p 100p 300p 1n)\n'
    if case == SKY:
        body += ('Xn out in 0 0 sky130_fd_pr__nfet_01v8 w=1 l=.15\n'
                 'Xp out in dd dd sky130_fd_pr__pfet_01v8 w=2 l=.15\nC1 out 0 30f\n')
        return body, 'out', '2p 1n'
    body += ('.model mn nmos(level=1 vto=0.4 kp=100u)\n'
             '.model mp pmos(level=1 vto=-0.4 kp=50u)\n')
    nets = ['out', 'a', 'b'] if case == 'ring' else ['out']
    for i, d in enumerate(nets):
        g = nets[i-1] if case == 'ring' else 'in'
        body += (f'Mn{i} {d} {g} 0 0 mn w=2u l=1u\n'
                 f'Mp{i} {d} {g} dd dd mp w=4u l=1u\nC{i} {d} 0 20f\n')
    if case == 'ring':
        body += 'Ikick 0 out PULSE(0 200u 50p 20p 20p 100p 10n)\n'
    return body, 'out', '2p 1n'


def stage_tt(folder, root):
    # The staged kit ships only the two 1.8 V cells. Use the same section,
    # scale and zero corner adjustments for both engines.
    lod = root/'models/parameters/lod.spice'
    files = [lod]
    lines = ['.lib tt', '.option scale=1u', f'.include "{lod}"',
             '.param sky130_fd_pr__nfet_01v8__dlc_rotweak=0 sky130_fd_pr__pfet_01v8__dlc_rotweak=0',
             '.param mc_mm_switch=0 mc_pr_switch=0']
    for kind in ('tt', 'mismatch'):
        for mos in ('nfet_01v8', 'pfet_01v8'):
            prefix = root/'cells'/mos/f'sky130_fd_pr__{mos}__{kind}'
            card = Path(f'{prefix}.corner.spice')
            files.append(card)
            if kind == 'tt':
                files.append(Path(f'{prefix}.pm3.spice'))
            lines.append(f'.include "{card}"')
    (folder/'sky.lib').write_text('\n'.join(lines+['.endl tt', '']))
    return {str(p.relative_to(root)): sha(p) for p in files}


def generate(case, folder, engine):
    body, node, tran = deck(case)
    lib = '.lib sky.lib tt\n' if case == SKY else ''
    title = '* M58 transient\n'
    (folder/'dut.sp').write_text(f'{title}{lib}{body}.tran {tran}\n.end\n')
    (folder/'ref.sp').write_text(
        f'{title}{lib}{body}.option klu\n.save v({node})\n.control\n'
        f'set numdgt=17\nset wr_singlescale\ntran {tran}\nlinearize v({node})\n'
        f'wrdata wave.dat v({node})\nquit\n.endc\n.end\n')
    return ['sim', '--netlist', 'dut.sp', '--probe', f'v({node})'] + (
        ['--accuracy', 'fast'] if case.endswith('-fast') else []) + (
        ['--osdi', engine] if case == SKY else [])


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def execute(cmd, folder, cache):
    env = dict(os.environ, OMP_NUM_THREADS='1', LC_ALL='C', ZAMS_CACHE_DIR=str(cache))
    start = time.perf_counter_ns()
    run = subprocess.run(cmd, cwd=folder, env=env, capture_output=True)
    elapsed = time.perf_counter_ns() - start
    if run.returncode:
        raise RuntimeError(f'{cmd}: {run.stderr[-2000:]!r}')
    return run, elapsed


def reference(ng, folder):
    wave = folder/'wave.dat'
    wave.unlink(missing_ok=True)
    run, elapsed = execute([ng, '-n', '-b', 'ref.sp'], folder, folder/'ng-cache')
    log = run.stdout + run.stderr
    (folder/'ng.log').write_bytes(log)
    if b'Using KLU as Direct Linear Solver' not in log or any(
            x in log.lower() for x in (b'error', b'abort', b'fatal', b'failed')):
        raise RuntimeError(f'check {folder}/ng.log for KLU or solver errors')
    return wave.read_bytes(), elapsed


def peak(csv, other, ng=False):
    def parse(data, separator):
        lines = data.splitlines()
        if separator:
            lines = lines[1:]
        values = []
        for line in lines:
            t, v = map(float, line.split(separator))
            if not (math.isfinite(t) and math.isfinite(v)) or (values and t <= values[-1][0]):
                raise ValueError(f'bad sample: {line}')
            values.append((t, v))
        return values
    z = parse(csv, b',')
    ref = parse(other, None if ng else b',')
    if not z or not ref:
        raise ValueError('missing waveform')
    if ng and ref[0][0] == 0 and z[0][0] > 0:
        ref.pop(0)
    if not z or len(z) != len(ref) or any(
            not math.isclose(a[0], b[0], rel_tol=1e-10) for a, b in zip(z, ref)):
        raise ValueError(f'print grids differ: {len(z)}, {len(ref)}')
    return max(abs(a[1]-b[1]) for a, b in zip(z, ref))


def profile_record(run):
    log = run.stderr.decode()
    steps = re.search(r'profile accepted=(\d+) rejected=(\d+)', log)
    digest = re.search(r'trajectory_hash=([0-9a-f]+)', log)
    if not steps or not digest:
        raise ValueError('incomplete trajectory profile')
    return dict(accepted=int(steps[1]), rejected=int(steps[2]), digest=digest[1])


def startup(run):
    return json.loads(next(line.split(b'=', 1)[1] for line in run.stderr.splitlines()
                           if line.startswith(b'startup_timings=')))


def profile_cache(folder, args, bins):
    # Independent of the uninstrumented wall-clock series. Only the
    # simulator's card cache is cold. No host page cache is flushed.
    result = {key: {'cold': [], 'warm': []} for key in bins}
    for i in range(5):
        for label in (reversed(bins) if i % 2 else bins):
            cache = folder/f'{label}-profile-{i}'
            cmd = [bins[label], *args, '--profile']
            cold, _ = execute(cmd, folder, cache)
            cards = cache/'spice-cards'

            def inventory():
                return {p.name: (p.stat().st_mtime_ns, p.stat().st_size) for p in cards.iterdir()}

            written = inventory()
            if not {'.tree', '.deps', '.bin'} <= {Path(p).suffix for p in written}:
                raise ValueError('incomplete card cache')
            warm, _ = execute(cmd, folder, cache)
            if written != inventory() or cold.stdout != warm.stdout:
                raise ValueError('cache changed during warm run')
            record = result[label]
            record['cold'].append(startup(cold))
            record['warm'].append(startup(warm))
            record.update(files=len(written), bytes=sum(n for _, n in written.values()))
    return result


def check(case, folder, args, bins, ng):
    csv = trajectory = None
    for label, exe in bins.items():
        for threads in THREADS:
            cmd = [exe, *args, '--threads', str(threads), '--profile', '--phase-counters']
            run, _ = execute(cmd, folder, folder/label)
            if csv is None:
                csv = run.stdout
                trajectory = profile_record(run)
                (folder/'wave.csv').write_bytes(csv)
            if csv != run.stdout or trajectory != profile_record(run):
                raise ValueError(f'{case} {label} {threads}T differs')
            if threads == 1:
                (folder/f'{label}.log').write_bytes(run.stderr)
    tighter, _ = execute([bins['after'], *args, '--reltol', '1e-5'], folder, folder/'after')
    wave, _ = reference(ng, folder)
    return dict(csv=sha(folder/'wave.csv'), deck=sha(folder/'dut.sp'), ref=sha(folder/'ref.sp'),
                trajectory=trajectory, ng_peak=peak(csv, wave, True),
                tight_peak=peak(csv, tighter.stdout))


def timings(case, folder, args, bins, ng, repeats):
    times = {key: [] for key in [*bins, 'ng']}
    expected = (folder/'wave.csv').read_bytes()
    labels = list(times)
    for i in range(repeats+1):
        # Rotate the middle position too when comparing three engines.
        offset = (i // 2) % len(labels)
        order = labels[offset:] + labels[:offset]
        for label in (reversed(order) if i % 2 else order):
            if label == 'ng':
                wave, ns = reference(ng, folder)
                if peak(expected, wave, True) > .002:
                    raise ValueError(f'{case} timed reference outside tolerance')
            else:
                cmd = [bins[label], *args, '--threads', '1']
                cache = folder/label
                if case == 'sky130-cold':
                    cache = folder/f'{label}-cold-{i}'
                    cache.mkdir()
                run, ns = execute(cmd, folder, cache)
                if run.stdout != expected:
                    raise ValueError(f'{case} changed output during timing')
            if i:
                times[label].append(ns)
    return times


def qualify(rows):
    required = set(CASES[:-1]) | {'sky130-cold', 'sky130-warm'}
    if set(rows) != required:
        return 5
    failed = False
    for name, row in rows.items():
        durations = row['ns']
        if not {'after', 'ng'} <= durations.keys() or len({len(v) for v in durations.values()}) != 1:
            return 5
        if any(len(v) < 5 or any(type(t) is not int or t <= 0 for t in v)
               for v in row['ns'].values()):
            return 5
        med = {k: statistics.median(v) for k, v in durations.items()}
        speed = med['ng']/med['after']
        ok = (med['ng'] >= med['after'] and
              max(row['ng_peak'], row['tight_peak']) <= .002)
        failed |= not ok
        print(name, med, f"{speed:.6f}x", 'target' if speed >= 1.5 else '',
              f"ng={row['ng_peak']:.6g} V tight={row['tight_peak']:.6g} V",
              'PASS' if ok else 'FAIL')
    return int(failed)


def inherited(source, m56, m57):
    if not m56 or not m57:
        print('Missing M56/M57 receipt', file=sys.stderr)
        return 5
    a, b = [json.loads(p.read_text()) for p in (m56, m57)]
    if any(r.get('source') != source for r in (a, b)):
        return 5
    eligible = [r for r in a['macros'] if 10000 <= r['mos'] <= 200000]
    if (len({r['name'] for r in eligible}) < 6 or a['threads'] != 1 or a['preset'] != 'ax'
            or any(r['klu_log'].find('Using KLU as Direct Linear Solver') < 0 for r in eligible)):
        return 5

    def ratio(x, y):
        if not (type(x) is int and type(y) is int and x > 0 and y > 0):
            raise ValueError('invalid receipt duration')
        return x/y

    speed = statistics.geometric_mean(ratio(r['ng_ns'], r['zams_ns']) for r in eligible)
    scaling = ratio(b['ns_6t'], b['ns_16t'])
    print(f'M56 {speed:.6f}x M57 {scaling:.6f}x')
    return int(speed < 4.5 or scaling < 1.8)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--zams', required=True, type=Path)
    parser.add_argument('--baseline', type=Path)
    parser.add_argument('--cpu', type=int, help='pin only the timed series to this CPU')
    parser.add_argument('--repeats', type=int, default=5)
    parser.add_argument('--accuracy-only', action='store_true')
    parser.add_argument('--inherited')
    parser.add_argument('--m56-receipt', type=Path)
    parser.add_argument('--m57-receipt', type=Path)
    opt = parser.parse_args()
    if opt.inherited and opt.accuracy_only:
        parser.error('inherited gate requires timings')
    if opt.cpu is not None and opt.cpu not in os.sched_getaffinity(0):
        parser.error('unavailable CPU')
    if opt.repeats < 5:
        parser.error('need at least five pairs')
    out = opt.out.resolve()
    out.mkdir(parents=True)
    ng = shutil.which(os.getenv('NGSPICE', 'ngspice'))
    if not ng:
        raise FileNotFoundError('missing ngspice-47')
    ng = Path(ng).resolve(strict=True)
    version = subprocess.check_output([ng, '-v'], stderr=subprocess.STDOUT)
    if b'ngspice-47 ' not in version:
        raise FileNotFoundError('ngspice-47 required')
    root = Path(os.environ['ZAMS_OSDI_DIR']).resolve()
    engine = root/'osdi/bsim4_ecl.osdi'
    bins = {'after': opt.zams.resolve()}
    if opt.baseline:
        bins['before'] = opt.baseline.resolve()
    rows = {}
    report = dict(cpu=platform.processor(), affinity=sorted(os.sched_getaffinity(0)),
                  executable={k: sha(v) for k, v in dict(bins, ng=ng).items()},
                  engine=sha(engine), timed_cpu=opt.cpu, warmups=1,
                  threads=THREADS, rows=rows)
    if Path('/proc/cpuinfo').exists():
        report['cpu'] = next((line.split(':', 1)[1].strip()
                              for line in Path('/proc/cpuinfo').read_text().splitlines()
                              if line.startswith('model name')), report['cpu'])
    for case in CASES:
        folder = out/case
        folder.mkdir()
        args = generate(case, folder, engine)
        if case == SKY:
            report['models'] = stage_tt(folder, root/'pdk_models/sky130-models')
            report['section'] = sha(folder/'sky.lib')
            report['cache'] = profile_cache(folder, args, bins)
        metrics = check(case, folder, args, bins, ng)
        for name in (['sky130-cold', 'sky130-warm'] if case == SKY else [case]):
            rows[name] = dict(metrics)
            if not opt.accuracy_only:
                if opt.cpu is not None:
                    os.sched_setaffinity(0, {opt.cpu})
                try:
                    rows[name]['ns'] = timings(name, folder, args, bins, ng, opt.repeats)
                finally:
                    if opt.cpu is not None:
                        os.sched_setaffinity(0, report['affinity'])
            (out/'results.json').write_text(json.dumps(report, indent=2)+'\n')
    if opt.accuracy_only:
        return int(any(max(row['ng_peak'], row['tight_peak']) > .002 for row in rows.values()))
    status = qualify(rows)
    if opt.inherited:
        prior = inherited(opt.inherited, opt.m56_receipt, opt.m57_receipt)
        return status or prior
    return status


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, RuntimeError) as exc:
        print(exc, file=sys.stderr)
        sys.exit(1)
    except (OSError, KeyError, subprocess.SubprocessError) as exc:
        print(exc, file=sys.stderr)
        sys.exit(5)
