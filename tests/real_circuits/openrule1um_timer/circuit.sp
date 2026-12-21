555-style relaxation oscillator with 1/3 and 2/3 supply thresholds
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
Rhi dd trip 10k
Rlo trip 0 10k
Rfeedback out trip 10k
* Comparator followed by inverting push-pull driver
Bcmp gate 0 v=1.65+1.65*tanh(12*(v(ramp)-v(trip)))
Mp out gate dd dd pch w=18u l=1u
Mn out gate 0 0 nch w=8u l=1u
Cout out 0 1p
Rtim out ramp 20k
Ctim ramp 0 50p
Istart ramp 0 PWL(0 0 10n 0 20n 250u 120n 250u 130n 0)
.tran 5n 6u 0 5n
.end
