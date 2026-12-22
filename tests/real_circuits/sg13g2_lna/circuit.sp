SG13G2 common-emitter LNA with 50 ohm source
* SPDX-FileCopyrightText: zams contributors
* SPDX-License-Identifier: Apache-2.0
.include npn13g2.inc
Vin in 0 dc 0.78 ac 1 sin(0.78 0.05 5g)
Rs in b 50
Vdd dd 0 1.5
Rc dd c 500
Cl c 0 100f
N1 c b 0 0 dut sw_et=0
.tran 10p 0.4n
.end
