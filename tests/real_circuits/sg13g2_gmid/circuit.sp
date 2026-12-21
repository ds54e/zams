LV complementary transconductance efficiency at fixed drain bias
* SPDX-FileCopyrightText: zams contributors
* SPDX-License-Identifier: Apache-2.0
.model nch nmos level=1 vto=0.4 kp=220u lambda=0.08
.model pch pmos level=1 vto=-0.42 kp=90u lambda=0.1
Vdd dd 0 1.2
Vg gn 0 0.5
Ep gp dd 0 gn 1
Vn dn 0 0.9
Vp dp dd -0.9
Mn dn gn 0 0 nch w=1u l=0.13u
Mp dp gp dd dd pch w=2u l=0.13u
.dc Vg 0.5 1.1 0.025
.end
