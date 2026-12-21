CMOS bandgap with 8:1 junction area ratio and ideal PTAT summing stage
* SPDX-FileCopyrightText: zams contributors
* SPDX-License-Identifier: Apache-2.0
Vdd dd 0 1.8
Ib g 0 10u
Mref g g dd dd pch w=4u l=0.15u
Ma a g dd dd pch w=4u l=0.15u
Mb b g dd dd pch w=4u l=0.15u
.model pch pmos level=1 vto=-0.5 kp=60u lambda=0.02
Da a 0 ds
Db b 0 dl
.model ds d(is=1e-15 n=1)
.model dl d(is=8e-15 n=1)
Eptat out a a b 11.1
Rload out 0 10meg
.temp -40 -25 -10 5 20 35 50 65 80 95 110 125
.end
