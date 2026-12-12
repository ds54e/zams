50 GHz forwarded-clock receiver with a 5 ppm data frequency offset
Vdd vdd 0 1
* First UI starts at 4294926.5 ps. A 12.5 mV offset moves the pilot
* crossing by 0.25 fs either side of 500 fs, early once per four UIs.
Vbias bias 0 PULSE(-0.0125 0.0125 4294966p 100f 100f 10p 80p)
Vpilot pilot bias PULSE(0 1 4294926.990p 20f 20f 8p 20p)
* First data crossing at 2000.05 fs into UI zero, then 0.1 fs slip per UI.
Vdata data 0 PULSE(0 1 4294928.49005p 20f 20f 8p 20.0001p)
Rseries recovered feedback 100
Rload feedback 0 10k
.tran 10n 4296940p
.end
