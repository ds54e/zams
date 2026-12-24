"""Drive a generated harness interactively, independently of the analog solver."""
import os
import queue
import subprocess
import sys
import threading

TIMEOUT = float(os.environ.get("ZAMS_REFERENCE_HOST_TIMEOUT", "30"))

# (arrival, sense reply, postponed drives, new absolute deadline)
SCRIPT = [
    (0, 0, "xz", -5),
    (1, 0, "zz", -2),
    (3, 0, "zx", -5),
    (5, 0, "10", 10),
    (10, 1, "11", 16),
    (12, 1, "01", -14),
    (16, 0, "z1", 16),
]


# The tick-5 expiry is coincident with an NBA. After the private reply
# the watcher must still report the public tick-5 arrival.
RENEWALS = {1: [(2, -3), (3, 9)], 3: [(5, 15)], 12: [(14, 16)]}


def run(close_before=None):
    peer = subprocess.Popen(sys.argv[1:], stdin=subprocess.PIPE,
                            stdout=subprocess.PIPE, text=True)
    frames = queue.Queue()

    def read():
        for line in peer.stdout:
            if line.startswith("ZAMS_COSIM_RUNNER_V4 07 "):
                import hashlib
                digest=hashlib.sha256(line.strip().encode()).hexdigest()
                print(digest,file=peer.stdin,flush=True)
                assert peer.stdout.readline()=="\n"
                assert peer.stdout.readline().strip()=="ZAMS_COSIM_RUNNER_V4 "+digest
            if line.startswith("ZAMS_COSIM "):
                frames.put(line.rstrip())
        frames.put("EOF")

    threading.Thread(target=read, daemon=True).start()
    try:
        for tick, sense, drives, deadline in SCRIPT:
            exchanges = [(str(tick), sense), (f"{tick} {drives}", deadline)]
            exchanges.extend((f"{at} RENEW", ack) for at, ack in RENEWALS.get(tick, []))
            for expected, reply in exchanges:
                frame = frames.get(timeout=TIMEOUT)
                assert frame == f"ZAMS_COSIM {expected}", (frame, expected)
                if expected == close_before:
                    peer.stdin.close()
                    assert peer.wait(timeout=TIMEOUT) != 0, "accepted premature EOF"
                    return
                peer.stdin.write(f"{reply}\n")
                peer.stdin.flush()
        peer.stdin.close()
        assert frames.get(timeout=TIMEOUT) == "EOF", "extra exchange after stop"
        assert peer.wait(timeout=TIMEOUT) == 0
    finally:
        peer.kill()
        peer.wait()


run()
run(close_before="0")
run(close_before="16 z1")
run(close_before="2 RENEW")
