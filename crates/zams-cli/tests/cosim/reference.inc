* Pure analog successive approximation. Each phase tries the next bit.
* A completed phase keeps the bit when the input exceeds its trial DAC.
Vphase2 p2 0 PWL(0 0 10p 0 10.01p 1)
Vphase1 p1 0 PWL(0 0 20p 0 20.01p 1)
Vphase0 p0 0 PWL(0 0 30p 0 30.01p 1)
Vdone done 0 PWL(0 0 40p 0 40.01p 1)
Bbit2 b2 0 V=v(p2)*(1-v(p1)+v(p1)*if(v(in)>0.5,1,0))
Bbit1 b1 0 V=v(p1)*(1-v(p0)+v(p0)*if(v(in)>(4*v(b2)+2)/8,1,0))
Bbit0 b0 0 V=v(p0)*(1-v(done)+v(done)*if(v(in)>(4*v(b2)+2*v(b1)+1)/8,1,0))
