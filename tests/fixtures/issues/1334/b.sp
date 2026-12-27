Clamped ramp into a capacitor
B1 x 0 V={min(1,max(0,(time-0.5u)/0.2u))}
C1 x 0 1n
.tran 20n 4u
.meas tran pk MAX i(b1) FROM=1u TO=4u
.meas tran rms RMS i(b1) FROM=1u TO=4u
.meas tran last WHEN i(b1)=-1m RISE=LAST
.end
