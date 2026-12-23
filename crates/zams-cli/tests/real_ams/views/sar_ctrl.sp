8-bit SAR, 1.8 V reference
Vdd vdd 0 1.8
* Change Vin during each conversion, well before the next aperture.
Vin in 0 PWL(0 0.06 6n 0.06 6.1n 1.73 26n 1.73 26.1n 0.51
+ 46n 0.51 46.1n 1.19 66n 1.19 66.1n 0.89 86n 0.89 86.1n 0.91)
.model track sw (ron=50 roff=1e13 vt=0.9 vh=0.05)
Ssample in hold sample 0 track
Chold hold 0 1p
Rleak hold 0 1e12
* Binary conductances. Each leg includes the driver's 10 ohms.
R0 b0 dac 1279990
R1 b1 dac 639990
R2 b2 dac 319990
R3 b3 dac 159990
R4 b4 dac 79990
R5 b5 dac 39990
R6 b6 dac 19990
R7 b7 dac 9990
Cdac dac 0 10f
* PMOS pair and NMOS mirror. Positive polarity when hold > dac.
.model p pmos (level=1 vto=-0.65 kp=100u lambda=0.002)
.model n nmos (level=1 vto=0.2 kp=200u lambda=0.002)
.subckt macro hold dac cmp rn
Vana va 0 3.3
Ib va tail 200u
Mh mir hold tail va p w=20u l=1u
Md cmp dac tail va p w=20u l=1u
Mref mir mir 0 0 n w=20u l=1u
Mout cmp mir 0 0 n w=20u l=1u
Cout cmp 0 1f
.ends
.subckt macro__svrnm hold dac cmp rn
Ecmp cmp 0 rn 0 1
.ends
Xcore hold dac cmp rn macro
Rbus rn 0 1g
.tran 10p 120n
.end
