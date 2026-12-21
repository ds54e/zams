Five-transistor OTA with mirror load and a 1 pF output pole
* SPDX-FileCopyrightText: zams contributors
* SPDX-License-Identifier: Apache-2.0
.model nch nmos level=1 vto=0.48 kp=160u lambda=0.08
.model pch pmos level=1 vto=-0.5 kp=60u lambda=0.09
Vdd dd 0 1.8
Vbias bias 0 0.72
Vin in 0 1.05 ac 1
Vref ref 0 1.05
Mtail tail bias 0 0 nch w=1u l=0.15u
Mplus left in tail 0 nch w=2u l=0.15u
Mminus out ref tail 0 nch w=2u l=0.15u
Mdiode left left dd dd pch w=4u l=0.15u
Mmirror out left dd dd pch w=4u l=0.15u
Cmirror left 0 30f
Cload out 0 1p
.op
.ac dec 10 1k 1g
.end
