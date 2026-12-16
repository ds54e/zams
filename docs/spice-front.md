# SPICE and Spectre numeric suffixes

Outside measurements, SPICE rejects a standalone `a` or `A` suffix. SPICE
ignores case, so it cannot distinguish atto from ampere by capitalization.
The diagnostic identifies the literal and the source line. Write `1e-18`
for atto or `1amp` for one ampere. A scaled current such as `1mA` is
unambiguous and equals `0.001` ampere.

| Context | Input | Meaning |
| --- | --- | --- |
| SPICE device value or parameter | `1000a` | Rejected. Write `1e-15` for 1000 atto or `1000amp` for 1000 amperes. |
| SPICE `.meas` or `.measure` operand | `1E-3A` or `1E-3a` | Both mean `0.001` ampere. |
| Spectre | `1000a` | Lowercase `a` means atto, so the value is `1e-15`. |
| Spectre | `1000A` | Uppercase `A` means ampere, so the value is `1000`. |

The [SPICE and Spectre guide](../crates/zams-cli/examples/spice-front.md)
covers netlist syntax, measurements and examples.
