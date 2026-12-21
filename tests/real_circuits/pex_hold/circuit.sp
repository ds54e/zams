Transmission-gate sample and hold with clocked comparator kickback
* SPDX-FileCopyrightText: zams contributors
* SPDX-License-Identifier: Apache-2.0
.model nch nmos level=1 vto=0.48 kp=160u lambda=0.08
.model pch pmos level=1 vto=-0.5 kp=60u lambda=0.09
Vdd dd 0 1.8
Vin in 0 pulse(0.3 1.15 1n 1n 1n 6n 20n)
Vclk clk 0 pulse(1.8 0 5n 100p 100p 8n 20n)
Ebar bar dd 0 clk 1
Mn hold clk in 0 nch w=4u l=0.15u
Mp hold bar in dd pch w=8u l=0.15u
Chold hold 0 500f
Rleak hold 0 100meg
Cfeed clk hold 3f
Vref ref 0 0.9
Veval eval 0 pulse(0 1.8 6n 100p 100p 6n 20n)
* Dynamic comparator with precharge and differential discharge
Mpre out eval dd dd pch w=2u l=0.15u
Mpreb ob eval dd dd pch w=2u l=0.15u
Mplus out hold tail 0 nch w=2u l=0.15u
Mminus ob ref tail 0 nch w=2u l=0.15u
Mtail tail eval 0 0 nch w=1u l=0.15u
Mkeep out ob dd dd pch w=2u l=0.15u
Mkeepb ob out dd dd pch w=2u l=0.15u
Cout out 0 60f
Cob ob 0 60f
Ckick out hold 8f
.tran 10p 16n 0 10p
.end
