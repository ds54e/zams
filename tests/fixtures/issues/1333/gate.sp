Charging current of an EXP source
V1 x 0 EXP(0 1 1u 100n 40u 100n)
M1 0 x 0 0 mm w=10m l=10u
.model mm nmos(level=1 tox=10n vto=0.3)
.tran 100n 4u
.meas tran fourth WHEN i(V1)=-5u RISE=4
.meas tran last WHEN i(V1)=-5u RISE=LAST
.meas tran late_rms RMS i(V1) FROM=3u TO=4u
.end
