Two-stage CMOS buffer with branched interconnect and mutual capacitance
* SPDX-FileCopyrightText: zams contributors
* SPDX-License-Identifier: Apache-2.0
.model nch nmos level=1 vto=0.48 kp=160u lambda=0.08
.model pch pmos level=1 vto=-0.5 kp=60u lambda=0.09
Vdd dd 0 1.8
Vin in 0 pulse(0 1.8 500p 100p 100p 2n 5n)
Mn1 src in 0 0 nch w=1u l=0.15u
Mp1 src in dd dd pch w=2u l=0.15u
Rvia src fork 15
Cdiff src 0 8f
Rmain fork gate 75
Rstub fork stub 115
Cfork fork 0 12f
Cstub stub 0 35f
Cgate gate 0 20f
Mn2 dst gate 0 0 nch w=3u l=0.15u
Mp2 dst gate dd dd pch w=6u l=0.15u
Rout dst out 80
Cdst dst 0 16f
Ccouple gate out 10f
Cload out 0 100f
.tran 5p 5n 0 5p
.end
