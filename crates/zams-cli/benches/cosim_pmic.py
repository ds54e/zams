"""Run the 100 us PMIC gate: cosim_pmic.py BASELINE_ZAMS CANDIDATE_ZAMS."""
from pathlib import Path
from statistics import median
from subprocess import check_output
from tempfile import TemporaryDirectory
import sys


def run(binary, directory, grid):
    fixture = Path(__file__).resolve().parents[1] / "tests/cosim/pmic/buck_ldo"
    directory.mkdir()
    stdout = check_output([
        binary, "cosim", "--top", "buck_control", "--digital-backend", "icarus",
        "--netlist", fixture.with_suffix(".sp"), "--sv", fixture.with_suffix(".sv"),
        "--connect", fixture.with_suffix(".json"), "--wave-grid", grid,
        "--threads", "1", "--max-step", "20n", "--errpreset", "liberal", "--profile"
    ], cwd=directory, text=True)
    fields = dict(line.split("=", 1) for line in stdout.splitlines() if "=" in line)
    assert fields["ipc_exchanges"] == "324" and fields["mesh_evictions"] == "0"
    assert fields["committed_trajectory_hash"] == "bdbeb4b2e848511a"
    assert fields["event_log_hash"] == "6c2c91516db7c380"
    return fields


def compare(binaries, scratch, grid):
    times = [[], []]
    for pair in range(6):  # Warm once, then alternate order.
        dirs = [scratch / f"{grid}-{pair}-{i}" for i in range(2)]
        for i in ([1, 0] if pair % 2 else [0, 1]):
            fields = run(binaries[i], dirs[i], grid)
            if i == 1:
                waste = int(fields["wasted_steps"])
                renewals = int(fields["private_renewals"])
                assert waste <= 9600 and renewals > 0, fields
            if pair:
                times[i].append(float(fields["analog_reserve_ms"]))
        for name in ["cosim.zwf", "cosim.events"]:
            assert (dirs[0] / name).read_bytes() == (dirs[1] / name).read_bytes(), (grid, name)
    ratio = median(new / old for old, new in zip(*times))
    print(f"{grid}: reserve ms baseline={times[0]}, candidate={times[1]}, "
          f"median paired ratio={ratio:.4f}, wasted_steps={waste}, private_renewals={renewals}")
    assert ratio <= 1 / 3, grid


if __name__ == "__main__":
    baseline, candidate = [Path(s).resolve(strict=True) for s in sys.argv[1:]]
    with TemporaryDirectory() as temp:
        for grid in ["uniform", "adaptive"]:
            compare([baseline, candidate], Path(temp), grid)
