Five-stage CMOS ring with a single startup impulse
* SPDX-FileCopyrightText: zams contributors
* SPDX-License-Identifier: Apache-2.0
.model nch nmos level=1 vto=0.65 kp=110u lambda=0.04
.model pch pmos level=1 vto=-0.7 kp=45u lambda=0.05
Vdd dd 0 3.3
Ikick 0 out PWL(0 0 50p 0 60p 1m 100p 1m 110p 0)
Mn1 a out 0 0 nch w=2u l=0.35u
Mp1 a out dd dd pch w=4u l=0.35u
C1 a 0 30f
Mn2 b a 0 0 nch w=2u l=0.35u
Mp2 b a dd dd pch w=4u l=0.35u
C2 b 0 30f
Mn3 c b 0 0 nch w=2u l=0.35u
Mp3 c b dd dd pch w=4u l=0.35u
C3 c 0 30f
Mn4 d c 0 0 nch w=2u l=0.35u
Mp4 d c dd dd pch w=4u l=0.35u
C4 d 0 30f
Mn5 out d 0 0 nch w=2u l=0.35u
Mp5 out d dd dd pch w=4u l=0.35u
C5 out 0 30f
.tran 5p 6n 0 5p
.end
