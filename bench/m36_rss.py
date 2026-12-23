"""Compare peak Linux RSS for two release builds of zams sim."""

import os
from pathlib import Path
from statistics import median
import sys
import tempfile


def ladder(path, nested):
    with path.open("w") as deck:
        print("PEX\nV1 n0 0 1", file=deck)
        if nested:
            print(".subckt mesh n0", file=deck)
        for i in range(500_000):
            print(f"R{i} n{i} n{i+1} 1k\nC{i} n{i+1} 0 2.4f", file=deck)
        if nested:
            print(".ends\nX1 n0 mesh", file=deck)
        print(".tran 1n 1n uic\n.end", file=deck)


def run(binary, deck, probe):
    # A fresh child and wait4 give each invocation its own high-water mark.
    with tempfile.TemporaryFile() as output:
        pid = os.fork()
        if pid == 0:
            try:
                os.dup2(output.fileno(), 1)
                os.execv(binary, [binary, "sim", "--netlist", deck, "--probe", probe])
            finally:
                os._exit(127)
        _, status, usage = os.wait4(pid, 0)
        if status:
            raise RuntimeError(f"{binary} exited with {os.waitstatus_to_exitcode(status)}")
        output.seek(0)
        return usage.ru_maxrss, output.read()


def compare(directory, binaries):
    for nested in (False, True):
        deck = directory / ("sub.sp" if nested else "flat.sp")
        probe = "v(x1.n1)" if nested else "v(n1)"
        ladder(deck, nested)
        peaks = [[], []]
        reference = None
        for trial in range(3):
            for i in (trial % 2, 1 - trial % 2):
                peak, trace = run(binaries[i], deck, probe)
                if reference is None:
                    reference = trace
                if trace != reference or not trace:
                    raise RuntimeError(f"{deck.name} output mismatch")
                peaks[i].append(peak)
                print(deck.name, binaries[i], peak, "KiB", flush=True)
        old, new = map(median, peaks)
        print(f"{deck.name} median {old} -> {new} KiB ({1-new/old:.1%} saved)")
        print(reference.decode().strip())


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: python3 bench/m36_rss.py BASE_ZAMS NEW_ZAMS")
    with tempfile.TemporaryDirectory() as temp:
        compare(Path(temp), sys.argv[1:])
