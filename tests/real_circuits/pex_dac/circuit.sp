Four-bit R-2R voltage DAC with code transitions 0 to 7 to 8 to 15
* SPDX-FileCopyrightText: zams contributors
* SPDX-License-Identifier: Apache-2.0
V0 d0 0 pulse(0 1.8 2n 100p 100p 20n 40n)
V1 d1 0 pulse(0 1.8 2n 100p 100p 20n 40n)
V2 d2 0 pulse(0 1.8 2n 100p 100p 20n 40n)
V3 d3 0 pulse(0 1.8 22.2n 100p 100p 50n 100n)
Rterm a 0 20k
R0 d0 a 20k
R1 d1 b 20k
R2 d2 c 20k
R3 d3 out 20k
Rab a b 10k
Rbc b c 10k
Rco c out 10k
Ca a 0 20f
Cb b 0 24f
Cc c 0 30f
Co out 0 120f
Cfeed d3 out 5f
.tran 50p 62n 0 50p
.end
