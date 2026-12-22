SG13G2 differential HBT LC oscillator
* SPDX-FileCopyrightText: zams contributors
* SPDX-License-Identifier: Apache-2.0
.include ../sg13g2_lna/npn13g2.inc
Vdd dd 0 1.5
Itail e 0 0.5m
N1 p n e 0 dut sw_et=0
N2 n p e 0 dut sw_et=0
Lp dd p 1n
Ln dd n 1n
Cp p 0 1p
Cn n 0 1p
Rp dd p 175
Rn dd n 175
Ikick 0 p PWL(0 0 50p 0 60p 1m 100p 1m 110p 0)
.tran 1p 12n 0 1p
.end
