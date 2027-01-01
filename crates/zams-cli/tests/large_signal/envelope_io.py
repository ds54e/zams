"""Exercise file-backed modulation and ordered, transactional envelope output."""
import csv
import io
import json
import os
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
from cli_report import run_report
import tempfile

zams = Path(sys.argv[1]).resolve()
fixture = Path(__file__).resolve().parents[1] / "sp/envelope.sp"


def run(work, *flags, **kwargs):
    return run_report([zams, "hb", "--envelope", "--netlist", "deck.sp",
                           "--dtau", "2u", "--probe", "v(src,ref)", *flags],
                          cwd=work, env={**os.environ, "TMPDIR": str(work / "tmp")},
                          text=True, capture_output=True, **kwargs)


with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    (work / "tmp").mkdir()
    deck = work / "deck.sp"
    deck.write_text(fixture.read_text())
    gains = work / "gain.csv"
    for kind in ["--iq", "--pwl"]:
        flags = [kind, "@gain.csv", "--points", "2"]
        # Accept CRLF and a final unterminated row exactly at the byte limit.
        gains.write_bytes(b"0,1\r\n" + b"1,0".ljust(64 * 1024))
        run(work, *flags, check=True)
        with gains.open("ab") as file:
            file.write(b" ")
        bad = run(work, *flags)
        assert bad.returncode and not bad.stdout and "row exceeds 64 KiB" in bad.stderr, bad

    deck.write_text(fixture.read_text().replace(".end", ".temp 20 35\n.end"))
    opts = ["--am", "0.5,125k", "--points", "32"]
    for fmt in ["json", "csv"]:
        def sweep(threads):
            return run(work, *opts, *(["--json"] if fmt == "json" else []), "--threads", threads, check=True)
        serial, parallel = sweep("1"), sweep("20")
        assert (serial.stdout, serial.stderr) == (parallel.stdout, parallel.stderr)
        if fmt == "json":
            rows = json.loads(serial.stdout)["rows"]
        else:
            rows = list(csv.reader(io.StringIO(serial.stdout)))[1:]
        assert [(float(r[0]), int(r[5])) for r in rows] == [
            (temp, h) for temp in (20, 35) for _ in range(32) for h in range(3)]
        assert not any((work / "tmp").iterdir())

    if sys.platform.startswith("linux"):
        import resource
        import signal

        def limit_file():
            # stdout is a pipe. Only the staged output hits this file limit.
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            resource.setrlimit(resource.RLIMIT_FSIZE, (1024, 1024))

        failed = run(work, *opts, "--threads", "1", preexec_fn=limit_file)
        assert failed.returncode and not failed.stdout and "File too large" in failed.stderr, failed
        assert not any((work / "tmp").iterdir())
