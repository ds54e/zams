Two-tone diode mixer with a buffered RF load
* Equal open-circuit peak volts per tone. Both sources contribute to bias.
.param vpk=1m
.temp 27
V1 src 0 SIN(0.35 {vpk} 1G 0 0 15)
V2 in src SIN(0.20 {vpk} 1.001G 0 0 70)
Rsrc in d 50
D1 d 0 DM
.model DM D(IS=1p N=1 TNOM=27)
Rbias d 0 1k
Ebuf buf 0 d 0 3
Rfilter buf out 75
Cout out 0 5p
RL out 0 100
.end
