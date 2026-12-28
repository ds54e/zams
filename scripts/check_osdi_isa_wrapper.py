#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Forward the complete command line to the OSDI ISA checker."""

import os
from pathlib import Path
import sys


if __name__ == "__main__":
    checker = Path(__file__).resolve().parents[1] / "crates/zams-osdi/pdk/check_osdi_isa.py"
    os.execv(sys.executable, [sys.executable, "-B", str(checker), *sys.argv[1:]])
