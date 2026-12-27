#!/usr/bin/env python3
"""K6 event peer. Mirror the sensed clock onto the analog inverter's pad."""

import hashlib
import struct
import sys


PROTOCOL = "ZAMS_COSIM_RUNNER_V4"
LAYOUT = (PROTOCOL + " 07 1000 0 clk:I:L:1:0000000000000000"
          " sense:I:L:1:0000000000000000 drive:O:L:1:0000000000000000")
HEADER = struct.Struct(">cQI")
BIT = struct.Struct(">cIQQ")


def main():
    if sys.argv[1:] == ["--protocol"]:
        print(PROTOCOL)
        return
    if "--stdio" not in sys.argv:
        sys.exit("expected --stdio")
    print(LAYOUT, flush=True)
    digest = hashlib.sha256(LAYOUT.encode()).hexdigest()
    if input() != digest:
        sys.exit("unexpected K6 port layout")
    print(digest, flush=True)
    for line in sys.stdin:
        version, data = line.split()
        packet = bytes.fromhex(data)
        tag, tick, count = HEADER.unpack_from(packet)
        if (version != PROTOCOL or tag != b"S" or count != 2 or
                len(packet) != HEADER.size + 2 * BIT.size):
            sys.exit("invalid K6 sense frame")
        clock = packet[HEADER.size:HEADER.size + BIT.size]
        if BIT.unpack(clock) not in ((b"L", 1, 0, 0), (b"L", 1, 1, 0)):
            sys.exit("unresolved K6 clock")
        print(PROTOCOL, (HEADER.pack(b"D", tick, 1) + clock).hex(), flush=True)


if __name__ == "__main__":
    main()
