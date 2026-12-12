"""Independent transient reference for the RF envelope gates."""
import math
import subprocess


def pa(model):
    return f"""SG13G2 PSP103 PA
.include "{model}"
.options temp=27 reltol=1e-8 abstol=1e-15 vntol=1e-10
Vdd rail 0 1.2
Rd rail drain 100
Rs source 0 10
Cs source 0 5n
Npa drain gate source 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=350 as=1.7e-13 ad=1.7e-13 ps=1.68u pd=1.68u ngcon=2
"""


def transient(work, ng, netlist, init, probe, step, stop):
    (work / "ref.sp").write_text(netlist + f"""
.control
{init}
set numdgt=17
set wr_singlescale
tran {step} {stop} 0 {step}
linearize v({probe})
wrdata transient.dat v({probe})
quit
.endc
.end
""")
    subprocess.run([ng, "-b", "ref.sp"], cwd=work, check=True, stdout=subprocess.DEVNULL)
    return [tuple(map(float, line.split())) for line in
            (work / "transient.dat").read_text().splitlines()]


def weight(x):
    # Convolving four unit-period boxes gives fourth-order harmonic nulls.
    x = abs(x)
    return ((4 - 6*x*x + 3*x**3) if x <= 1 else max(2-x, 0)**3) / 6


def accuracy(name, h, observed, expected):
    peak = max(map(abs, expected))
    error = max(abs(a-b) for a, b in zip(observed, expected)) / peak
    db = max(abs(20 * math.log10(abs(a/b))) for a, b in zip(observed, expected)
             if abs(b) >= 0.1 * peak)
    print(f"{name} h={h}: complex error {error:.3%} of peak, {db:.5f} dB", flush=True)
    assert peak > 1e-4 and error <= 0.01 and db <= 0.1, (name, h, peak, error, db)
