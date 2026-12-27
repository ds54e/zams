# Chopper noise qualification

Both SKY130 and SG13G2 pass the 1 MHz chopper checks at 1 and 10 kHz
with fixed drain–source polarity on each pass device. The largest total
PSD errors against the ngspice-47 reference are −0.034019 dB for SKY130
and −0.000415 dB for SG13G2.

## PSP103 drain–source orientation

The upstream PSP103 model encodes drain–source orientation in its
flicker coefficient. In `PSP103_module.include:1086-1088` (see the
[source checksum](../../../../scripts/osdi-inputs.sha256)), `sigVds`
starts at +1.0 and becomes −1.0 when `Vds < 0`. Line 1949 applies that
sign to channel flicker.

```verilog
I(DI,SI) <+ flicker_noise(sigVds * MULT_i * Sfl, EF_i, "flicker");
```

Line 1954 uses the same sign for `flickeredge`. Lines 1973 and 2177
export `sdint = sigVds` and `sfl = MULT_i * Sfl >= 0`. At 1 Hz the raw
coefficient is therefore `sdint * sfl`. The typed-law loader in
`crates/zams-osdi/src/arena.rs:2951-2952` uses its magnitude as the
physical power.

Run the [standalone probe](sg13_raw.c) from the repository root to
check `load_noise` and `load_noise_params` before any simulator processing.

```sh
ROOT="$HOME/zams-work/pdk_signoff_v045"
(cd "$ROOT" && sha256sum --quiet -c SHA256SUMS.txt)
tmp=$(mktemp -d)
cc -std=c11 -O2 crates/zams-cli/tests/v0300/sg13_raw.c -ldl -lm -o "$tmp/sg13_raw"
"$tmp/sg13_raw" "$ROOT/osdi/psp103.osdi" "$ROOT/decks/ihp_sg13g2_lv_flat.mod"
```

The measured PSP103 SHA256 was
`8234100d42604e8848c72149506b360ff39249c2d190ed4fb402f0d45e5aad48`.
The probe uses the TT card at 300.15 K and the fixture's
0.5 µm by 0.13 µm transistor. It holds G and GP at 1.2 V and B at ground.
The reverse case rounds the settled positive path's D and S voltages
from 0.346986 and 0.655118 V. Swapping the pins isolates orientation.

| D, S (V) | SDINT | SFL (A²/Hz) | Raw source 1 at 1 Hz (A²/Hz) | Power parameter, exponent |
| --- | ---: | ---: | ---: | ---: |
| 0.655, 0.347 | +1 | 5.645253907835234e-17 | +5.645253907835234e-17 | +5.645253907835234e-17, 1 |
| 0.347, 0.655 | −1 | 5.645253907835234e-17 | −5.645253907835234e-17 | −5.645253907835234e-17, 1 |

The probe exits **0** for these biases. It checks the raw sign against
`sdint`, the magnitude against `sfl` and the signed coefficient against
both `sdint * sfl` and the declared power at 1 Hz. The relative tolerance
is 10⁻¹². The exponent must be finite. [pdk.py](pdk.py) propagates exit 5
on a mismatch.

For each independent pass device, a constant sign cancels when the
folded amplitude is squared. If `Vds` changes sign **within one switching
period**, amplitudes at different phases can instead cancel each other.
The remaining Lane 4 check is coherent folding of signed amplitudes in
that case (`crates/zams-solve/src/osdi.rs:2214-2235`).

## Average spectra

```sh
ROOT="$HOME/zams-work/pdk_signoff_v045" python3 crates/zams-cli/tests/v0300/pdk.py \
  "$HOME/zams-work/fast-target/w07-s4/release-fast/zams"
```

These one-thread measurements used ngspice-47 and Zams 0.43.0
(base `ad40306b`) on Linux x86_64. The 1 ns, 0.5 ns and reference columns
give total output PSD in V²/Hz. Mesh change is 10 log10 of the 1 ns
result divided by the 0.5 ns result.

At both offsets, `chop()` asserts that each mesh agrees with the
reference within 0.5 dB for **both SKY130 and SG13G2** and 0.1 dB for
the ideal multiplier. The two meshes must agree within 0.1 dB. These
limits apply to the total and separately to white noise, diode flicker
and, for the pass devices, FET flicker.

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
