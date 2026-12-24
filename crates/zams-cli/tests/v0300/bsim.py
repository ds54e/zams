"""Stationary BSIM4 Welch and complex coherence oracle. Requires numpy, scipy."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.signal import csd, welch

CLI = Path(sys.argv[1]).resolve()
NG = Path(os.environ["ZAMS_OSDI_DIR"]).resolve() / "bin/ngspice"
LIB = NG.parents[1] / "osdi/bsim4_ecl.osdi"
DECK = Path(__file__).with_name("bsim.sp").read_text()


def check(mode):
    card = DECK.replace("5n 20n", "5n 655360n")
    if mode == "FNOIMOD=1":
        card = card.replace("tnoimod=2 fnoimod=0", "tnoimod=0 fnoimod=1")
    Path("dut.sp").write_text(card)
    with open("draws.csv", "w") as out:
        subprocess.run([CLI, "sim", "--netlist", "dut.sp", "--probe", "i(vd),i(vg)",
                        "--noise-fmax", "100Meg", "--noise-seed", "173", "--noise-flicker",
                        "--osdi", LIB, "--threads", "1"], check=True, stdout=out)
    # A noiseless 1-ohm CCVS reads the clamped drain current.
    corr = " onoise.m1.corl" if mode == "TNOIMOD=2" else ""
    Path("oracle.sp").write_text(card.split(".tran")[0] + f"""
Hout out 0 vd 1
.control
set wr_singlescale
set numdgt=17
noise v(out) vg lin 1024 97656.25 100Meg 1
setplot noise1
wrdata ref.dat onoise_spectrum{corr}
quit
.endc
.end
""")
    subprocess.run([NG, "-b", "oracle.sp"], check=True, stdout=subprocess.DEVNULL)
    ref = np.loadtxt("ref.dat")
    _, drain, gate = np.loadtxt("draws.csv", delimiter=",", skiprows=1).T
    opts = dict(fs=2e8, nperseg=2048, window="hann", noverlap=1024)
    freq, psd = welch(drain, **opts)
    np.testing.assert_allclose(freq[1:], ref[:, 0])
    # Skip DC and its adjacent detrending bin. Each segment has 50% overlap.
    ratio = psd[1:]/ref[:, 1]**2
    for lo, hi in [(1, 11), (11, 51), (51, 102)]:
        db = 10*np.log10(ratio[lo:hi].mean())
        print(mode, freq[lo+1], freq[hi], "error dB", db)
        assert abs(db) <= .5
    if corr:
        # Only the coherent pair drives the gate. Its normalized quadrature
        # equals the drain's correlated amplitude / total drain amplitude.
        cross = csd(drain, gate, **opts)[1]
        norm = cross/np.sqrt(psd*welch(gate, **opts)[1])
        measured = norm[2:103].mean()
        expected = 1j*ref[0, 2]/ref[0, 1]
        print("normalized cross-spectrum", measured, "expected", expected)
        assert abs(measured-expected) < .03


with tempfile.TemporaryDirectory() as tmp:
    os.chdir(tmp)
    assert "ngspice-47" in subprocess.check_output([NG, "-v"], text=True)
    for case in ["FNOIMOD=1", "TNOIMOD=2"]:
        check(case)
