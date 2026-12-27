# Chopper noise qualification

## Lane 4 handoff for w08-s8

**SG13G2 is blocked at the PSP103 noise callback.** Reproduce from the
repository root on Linux with the trusted signoff bundle. This probe uses
one NMOS and no orbit, sideband summation or simulator noise code.

```sh
ROOT="$HOME/zams-work/pdk_signoff_v045"
(cd "$ROOT" && sha256sum --quiet -c SHA256SUMS.txt)
tmp=$(mktemp -d)
cc -std=c11 -O2 crates/zams-cli/tests/v0300/sg13_raw.c -ldl -lm -o "$tmp/sg13_raw"
"$tmp/sg13_raw" "$ROOT/osdi/psp103.osdi" "$ROOT/decks/ihp_sg13g2_lv_flat.mod"
```

The measured PSP103 SHA256 was
`8234100d42604e8848c72149506b360ff39249c2d190ed4fb402f0d45e5aad48`.
The [probe](sg13_raw.c) uses the TT card at 300.15 K and the fixture's
0.5 µm by 0.13 µm transistor. It holds G and GP at 1.2 V and B at ground.
The reverse case rounds the settled positive path's D and S voltages
from 0.346986 and 0.655118 V. Swapping the pins isolates orientation.

| D, S (V) | SDINT | SFL (A²/Hz) | Raw source 1 at 1 Hz (A²/Hz) | Power parameter, exponent |
| --- | ---: | ---: | ---: | ---: |
| 0.655, 0.347 | +1 | 5.645253907835234e-17 | +5.645253907835234e-17 | +5.645253907835234e-17, 1 |
| 0.347, 0.655 | −1 | 5.645253907835234e-17 | −5.645253907835234e-17 | −5.645253907835234e-17, 1 |

The probe exits **5**. The signed value tracks SDINT × SFL. Branch
orientation can change a coherent injection's sign. A scalar power
spectral density must stay nonnegative.

1. At `39118252`, `crates/zams-osdi/src/arena.rs:2894` calls the native
   OSDI 0.4 `load_noise`. Slot 1 (`flicker`) is already negative on return.
   The separate `load_noise_params` at line 3200 returns the same sign.
2. `arena.rs:2938-2953` reverses the sign of a negative typed flicker
   density before the rejection at lines 2977–2980. This affects both
   the 1 Hz sample (line 3190) and the spectrum tape (line 3033).
   The pinned PSP103 bypasses the generic branch at
   `crates/zams-osdi/src/noise.rs:247-250` via `arena.rs:3208`.
3. `crates/zams-solve/src/osdi.rs:2125,2171-2172,2214-2235` reads the
   converted values. The direct PNoise CLI therefore exits 0 here.
   The raw-source check in [pdk.py](pdk.py) runs separately and fails
   qualification even if every output bin is positive.

Lane 4 should verify the pinned descriptor's orientation convention and
keep the physical power and signed branch weights separate. Reject
unexplained negative densities before conversion. Check both bias
directions and a period crossing zero VDS, where the orientation matters
for the coherent fold. The present probe deliberately reports the raw ABI
value even if a host adapter changes.

## Average spectra

```sh
ROOT="$HOME/zams-work/pdk_signoff_v045" python3 crates/zams-cli/tests/v0300/pdk.py \
  "$HOME/zams-work/fast-target/w07-s6/release-fast/zams"
```

These one-thread measurements used ngspice-47 and Zams 0.43.0 at
`39118252` on Linux x86_64. The 1 ns, 0.5 ns and reference columns
give output PSD in V²/Hz. Mesh change is 10 log10 of the 1 ns result
divided by the 0.5 ns result. Both meshes must agree with the reference
within 0.1 dB for the ideal deck and 0.5 dB for the pass FETs. The
mesh limit is 0.1 dB for each component and total at both offsets.
The SG13G2 spectra are diagnostic while the native check fails.

| Deck | Hz | 1 ns | 0.5 ns | Reference | 1 ns error (dB) | Mesh (dB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ideal | 1000 | 7.845785276e-18 | 7.844621471e-18 | 7.844328634e-18 | +0.000806 | +0.000644 |
| Ideal | 10000 | 7.846324603e-18 | 7.845160796e-18 | 7.844867959e-18 | +0.000806 | +0.000644 |
| SKY130 | 1000 | 8.714670417e-15 | 8.767691309e-15 | 8.783201868e-15 | −0.034019 | −0.026343 |
| SKY130 | 10000 | 1.292921661e-15 | 1.300601984e-15 | 1.302848619e-15 | −0.033217 | −0.025722 |
| SG13G2 | 1000 | 2.326204745e-13 | 2.326231398e-13 | 2.326427136e-13 | −0.000415 | −0.000050 |
| SG13G2 | 10000 | 2.347651732e-14 | 2.347678794e-14 | 2.347874478e-14 | −0.000412 | −0.000050 |

## Separating the reference error from mesh error

The old check reused one ideal diode coefficient across all three decks.
It only printed errors, paired rows with a truncating `zip` and caught
exit 5 to continue to the next deck. This let a failed run return success.

For a 50% square clock, let a and b be the signed 1 Hz output amplitudes
of one 1/f^α process on the two plateaus. The baseband term is
`((a+b)/2)²/f^α`. Each positive odd n adds
`((a-b)/(πn))² [(nF−f)^−α + (nF+f)^−α]` at F = 1 MHz.
The ideal multiplier has b = −a. For α = 1 the sharp-edge, low-offset
limit gives the old coefficient 7 ζ(3)/π² ≈ 0.8526. The test includes
the finite ramp's sinc attenuation and the mean-square gain for shot noise.

For pass FETs, stationary ngspice noise at each gate bias gives the
white floor and separate diode and channel powers. SKY130 uses native
BSIM4 (α = 0.84). SG13G2 uses the same PSP103 binary as Zams (α = 1).
AC transfer from Iin sets the common diode's polarity. Independent
devices retain baseband sensitivity. Average the white power directly.
For flicker, integrate each source's amplitude over the two plateaus
and 32 midpoint intervals per ramp. For harmonic n, sum
`Δa exp(−2πint)/(2πin)` over amplitude jumps at normalized times t.
Use the squared modulus for both sidebands through n = 999. Increasing
to 96 intervals changed the total reference by less than 0.00001 dB.
This quasistatic approximation omits dynamic charge during the ramps.

Setting only diode KF to zero isolates pass-device flicker after
subtracting the white floor. It supplies 99.809% and 98.726% of the
SKY130 totals at 1 ns. Changing the reference shifts the prediction by
+26.738376 and +18.450787 dB. Adding the measured residuals of −0.034019
and −0.033217 dB recovers the old +26.704357 and +18.417570 dB errors.

Refining shooting to 62.5 ps gave 8.782537266e-15 and 1.302754159e-15
V²/Hz for SKY130, −0.000329 and −0.000315 dB from the reference.
The 1 ns results differ from those values by −0.033690 and −0.032903 dB.
The last halving from 125 ps changed both by less than 0.0005 dB.
The residual includes both mesh and reference approximations. These
measurements show no independent error in the LPTV flicker fold.
Sampled RC variance uses a separate integral over the folded Nyquist band.
