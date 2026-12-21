Four-stage CMOS buffer with distributed gate loads
* SPDX-FileCopyrightText: zams contributors
* SPDX-License-Identifier: Apache-2.0
.option reltol=1e-6 abstol=1e-14 vntol=1e-9
.param use_bsim3=0
.if (use_bsim3)
.model nch nmos level=8 version=3.3.0 vth0=0.65 tox=20n u0=450
.model pch pmos level=8 version=3.3.0 vth0=-0.65 tox=20n u0=200
.else
.model nch nmos level=1 vto=0.65 kp=78u lambda=0.025
.model pch pmos level=1 vto=-0.65 kp=35u lambda=0.025
.endif
Vdd dd 0 3.3
Vin in 0 pulse(0 3.3 1n 200p 200p 6n 15n)
Mn1 a in 0 0 nch w=4u l=1u
Mp1 a in dd dd pch w=9u l=1u
Ca a 0 60f
Mn2 b a 0 0 nch w=4u l=1u
Mp2 b a dd dd pch w=9u l=1u
Cb b 0 60f
Mn3 c b 0 0 nch w=8u l=1u
Mp3 c b dd dd pch w=18u l=1u
Cc c 0 120f
Mn4 out c 0 0 nch w=16u l=1u
Mp4 out c dd dd pch w=36u l=1u
Cl out 0 250f
.tran 20p 14n 0 20p
.end
