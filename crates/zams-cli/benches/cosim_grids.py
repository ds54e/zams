"""Compare event-mode wave grids. Arguments: built zams executable, SG13G2 bundle."""
from pathlib import Path
from statistics import median
from subprocess import check_output
from tempfile import TemporaryDirectory
from time import perf_counter
import sys


def measure(zams, bundle, work, name):
    tests = Path(__file__).resolve().parents[1] / "tests"
    fixtures = tests / "cosim/psp103"
    deck = (fixtures / f"{name}.sp").read_text()
    models = bundle / "decks/ihp_sg13g2_lv_flat.mod"
    deck = deck.replace("@MODELS@", str(models)).replace("@DEVICES@", str(tests / "silicon_corpus/devices.inc"))
    (work / "dut.sp").write_text(deck)
    common = [zams, "cosim", "--mode", "event", "--digital-backend", "icarus", "--profile",
              "--netlist", "dut.sp", "--osdi", bundle / "osdi/psp103.osdi", "--top", name,
              "--sv", fixtures / f"{name}.sv", "--connect", fixtures / f"{name}.json"]
    reference = None
    for threads in ["1", "20"]:
        ratios, host_ratios = [], []
        for pair in range(6):  # Pair zero warms both grids.
            timing = {}
            for grid in (["uniform", "adaptive"] if pair % 2 else ["adaptive", "uniform"]):
                tag = f"{name}-{threads}-{pair}-{grid}"
                wave, log = work / (tag + ".zwf"), work / (tag + ".events")
                cmd = common + ["--threads", threads, "--wave-grid", grid, "--wave-out", wave, "--event-log", log]
                start = perf_counter()
                result = check_output(cmd, cwd=work, text=True)
                wall = perf_counter() - start
                fields = dict(line.split("=", 1) for line in result.splitlines() if "=" in line)
                trace = (fields["event_log_hash"], log.read_bytes())
                if reference is None:
                    reference = trace
                assert trace == reference, tag
                host = sum(float(v) for k, v in fields.items() if k.endswith("_ms") and k != "sv_wait_io_ms")
                timing[grid] = wall, host
            if pair:
                (uw, uh), (aw, ah) = timing["uniform"], timing["adaptive"]
                ratios.append(uw / aw)
                host_ratios.append(uh / ah)
                print(f"{name} {threads}T pair {pair} uniform/adaptive ms {uw*1000:.2f}/{aw*1000:.2f}, "
                      f"host ms {uh:.2f}/{ah:.2f}", flush=True)
        print(f"{name} {threads}T wall median {median(ratios):.3f} range {min(ratios):.3f}..{max(ratios):.3f}, "
              f"host median {median(host_ratios):.3f}, event_log_hash {reference[0]}", flush=True)


if __name__ == "__main__":
    executable, pdk = (Path(arg).resolve() for arg in sys.argv[1:])
    with TemporaryDirectory() as directory:
        for circuit in ["sar", "pll"]:
            measure(executable, pdk, Path(directory), circuit)
