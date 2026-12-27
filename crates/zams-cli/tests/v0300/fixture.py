"""Shared PDK configuration for the converter and PLL oracles."""
import os
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
CLI = Path(sys.argv[1]).resolve()
ROOT = Path(os.environ.get("ZAMS_OSDI_DIR") or os.environ["ROOT"]).resolve()


def white_model():
    # Disable the six flicker coefficients in each PSP card for white-only runs.
    model = (ROOT / "decks/ihp_sg13g2_lv_flat.mod").read_text()
    white, count = re.subn(r"((?:nfa|nfb|nfc)(?:edge)?lw)=[^ ]+", r"\g<1>=0", model)
    assert count > 0
    Path("white.inc").write_text(white)
