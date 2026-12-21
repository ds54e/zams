Cross-coupled LC oscillator with tail bias and tuning bank
* SPDX-FileCopyrightText: zams contributors
* SPDX-License-Identifier: Apache-2.0
.model nch nmos level=1 vto=0.4 kp=220u lambda=0.08
Vdd dd 0 1.2
Itail tail 0 600u
Mn1 out neg tail 0 nch w=4u l=0.13u
Mn2 neg out tail 0 nch w=4u l=0.13u
Lp dd out 4n
Ln dd neg 4n
Rp dd out 1.5k
Rn dd neg 1.5k
Cp out 0 1p
Cn neg 0 1p
Vtune tune 0 1.2
Mtune bank tune 0 0 nch w=8u l=0.13u
Cbank out bank 200f
Mtrim trim tune 0 0 nch w=8u l=0.13u
Ctrim neg trim 200f
Ikick 0 out PWL(0 0 50p 0 60p 1m 100p 1m 110p 0)
.tran 5p 14n 0 5p
.end
