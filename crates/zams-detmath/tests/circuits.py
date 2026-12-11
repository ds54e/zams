"""Compare two archived PSP103 measurements against system libm in fresh ngspice processes."""
import argparse
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def rising_edges(rows, column):
    return [
        a[0] + (b[0] - a[0]) * (0.6 - a[column]) / (b[column] - a[column])
        for a, b in zip(rows, rows[1:])
        if a[column] < 0.6 <= b[column]
    ]


def resolve_time(rows):
    return rising_edges(rows, 2)[0] - rising_edges(rows, 1)[0]


def frequency(rows):
    edges = rising_edges(rows, 1)
    return (len(edges) - 3) / (edges[-1] - edges[2])


def run(root, source, lib, tmp):
    # The archived decks contain both relative paths and original checkout paths.
    data = tmp / "waveform.dat"
    data.unlink(missing_ok=True)
    lines = []
    for line in source.read_text().splitlines():
        fields = line.split()
        if fields and fields[0].lower() == ".include":
            path = fields[1].strip("\"'")
            if "/third_party/osdi/" in path:
                path = root / path.split("/third_party/osdi/", 1)[1]
            else:
                path = source.parent / path
            line = f'{fields[0]} "{path.resolve()}"'
        elif fields and fields[0].lower() == "pre_osdi":
            line = "pre_osdi ./psp103.osdi"
        elif fields and fields[0] == "wrdata":
            line = " ".join(["wrdata", str(data), *fields[2:]])
        lines.append(line)
    deck = tmp / "input.sp"
    deck.write_text("\n".join(lines) + "\n")
    env = os.environ.copy()
    env.pop("LD_PRELOAD", None)
    if lib:
        env.update(LD_PRELOAD=str(lib), LD_DEBUG="bindings", LD_DEBUG_OUTPUT=str(tmp / "bindings"))
    subprocess.run([root / "bin/ngspice", "-b", deck], cwd=tmp, env=env, check=True)
    if lib:
        trace, = tmp.glob("bindings.*")
        symbols = {
            line.rsplit("`", 1)[-1].rstrip("'")
            for line in trace.read_text().splitlines()
            if f"psp103.osdi [0] to {lib} [0]:" in line
        }
        missing = {"exp", "exp2", "floor", "log", "pow"} - symbols
        if missing:
            raise RuntimeError(f"PSP103 did not bind {sorted(missing)} to {lib}")
        trace.unlink()
    return [list(map(float, line.split())) for line in data.read_text().splitlines()[1:]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("osdi_dir", type=Path)
    parser.add_argument("cdylib", type=Path)
    args = parser.parse_args()
    root = args.osdi_dir.resolve(strict=True)
    lib = args.cdylib.resolve(strict=True)
    cases = [
        ("StrongARM resolve time (s)", "kt5/kt5_comp_sensitivity.sp", resolve_time),
        ("Ring11 frequency (Hz)", "decks/psp103_ring11_tt_27c.sp", frequency),
    ]
    with TemporaryDirectory() as tmp:
        (Path(tmp) / "psp103.osdi").symlink_to(root / "osdi/psp103.osdi")
        for label, filename, measure in cases:
            source = root / "oracle" / filename
            baseline, actual = [
                measure(run(root, source, preload, Path(tmp))) for preload in (None, lib)
            ]
            ppm = abs(actual / baseline - 1.0) * 1e6
            print(f"{label}: libm={baseline:.16g} detmath={actual:.16g} delta={ppm:.6g} ppm")
            if not ppm < 1.0:
                raise SystemExit(f"{label} exceeds the 1 ppm tolerance")


if __name__ == "__main__":
    main()
