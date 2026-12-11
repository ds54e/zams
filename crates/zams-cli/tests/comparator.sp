B-source oracle for a 100ps rise and fall
Vin vin 0 PWL(0 0 100p 1 160p 1 260p 0)
Rrc vin rc 1k
Crc rc 0 32f
Bcmp cmp 0 V=(V(vin) > 0.55)
* On either linear input slope, a 7ps delay is a 0.07V shift.
Bout out 0 V=(time < 150p ? min(1,max(0,(V(vin)-0.62)/0.20)) : min(1,max(0,(V(vin)-0.12)/0.36)))
Babove up 0 V=(V(rc) > 0.43)
Bbelow down 0 V=(V(rc) < 0.30)
.tran 0.05p 330p 0 0.05p
.measure tran cmp_r when v(cmp)=0.5 rise=1
.measure tran cmp_f when v(cmp)=0.5 fall=1
.measure tran out_r when v(out)=0.5 rise=1
.measure tran out_f when v(out)=0.5 fall=1
.measure tran rc_r when v(up)=0.5 rise=1
.measure tran rc_f when v(down)=0.5 rise=1
.end
