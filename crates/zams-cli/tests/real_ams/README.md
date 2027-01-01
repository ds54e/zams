# Verify three closed-loop AMS macros

On Linux, install Icarus Verilog with `vvp` and a C compiler for VPI. Run the
[integration tests](../suite_l11_v017_v022/v022_real_ams_macros.rs) from the
workspace root. Icarus runs over VPI and over the SystemVerilog pipe. If Xezim
is installed, it must match both.

```sh
cargo test --offline --locked -p zams-cli --test suite_l11_v017_v022 v022_real_ams_macros
```

The SPICE decks, SystemVerilog controllers and connection maps in this directory
use level 1 MOS models and require no external PDK.

| Macro | Measurement |
| --- | --- |
| SAR ADC | Check all eight DAC trials and the final code within one LSB at six inputs. The input changes while the sampling switch is open. |
| Integer-N PLL | Check that the mean control voltage settles from above and below. Measure four ring periods at a time against the 250 MHz reference with a 0.2% tolerance. |
| Trimmed LDO | Check monotonic acquisition and 1.2 V ±3% regulation through a 500 µA load increase at 200 ns and a reference offset at 240 ns. |

The PLL testbench uses `Rbias` and `Rbleed` to set the DC bias. At lock,
the charge pump balances the current through these resistors, leaving a
bounded static phase offset between the reference and the divided clock.
With `Rbias` at 6.9 kΩ the ring starts fast and DN pulses slow it down.
At 7.4 kΩ the ring starts near 0.97 GHz and UP pulses bring it to 1 GHz.

In event mode, the RTL clocks preempt speculative analog steps. The tests
require positive `rollback_count`, `wasted_steps` and `lte_rejections`.
The last counter appears with `--profile` and sums local truncation error
rejections across analog islands. Each backend restores a checkpoint and
runs `--verify-cold`. The tests compare the committed trajectory hash,
the complete event log and every byte of the uniform XWF2 recording
across runs and backends.
