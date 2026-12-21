Differential folded cascode with PMOS common-gate branches
* SPDX-FileCopyrightText: zams contributors
* SPDX-License-Identifier: Apache-2.0
.model nch nmos level=1 vto=0.65 kp=110u lambda=0.04
.model pch pmos level=1 vto=-0.7 kp=45u lambda=0.05
Vdd dd 0 3.3
Vin in 0 1.55 ac 1
Vref ref 0 1.55
Vfold gate 0 1.5
Itail tail 0 80u
Mleft a in tail 0 nch w=8u l=0.35u
Mright b ref tail 0 nch w=8u l=0.35u
Ileft dd a 90u
Iright dd b 90u
Mfoldl inv gate a dd pch w=8u l=0.35u
Mfoldr out gate b dd pch w=8u l=0.35u
Rl inv 0 30k
Rr out 0 30k
Cl inv 0 500f
Cr out 0 500f
.op
.ac dec 10 1k 1g
.end
