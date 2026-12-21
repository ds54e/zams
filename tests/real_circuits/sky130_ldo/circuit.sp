PMOS LDO with 2:1 feedback and pulsed current sink
* SPDX-FileCopyrightText: zams contributors
* SPDX-License-Identifier: Apache-2.0
.model pch pmos level=1 vto=-0.5 kp=60u lambda=0.09
Vdd dd 0 1.8
Vref ref 0 0.6
Voffset bias 0 1
Eamp drive bias fb ref 30
Rgate drive gate 1k
Cgate gate 0 1p
Mpass out gate dd dd pch w=10u l=0.15u
Rtop out fb 60k
Rbot fb 0 60k
Cout out 0 200p
Iload out 0 pulse(50u 500u 100n 5n 5n 200n 1u)
.tran 1n 500n 0 1n
.end
