* pass-transistor chopper
.include sky130.inc
Iin 0 x dc 100u ac 1
D1 x 0 dm
.model dm d(is=1e-15 kf=1e-12 af=1)
Vclk clk 0 pulse(0 1.8 0 1n 1n 499n 1u)
Vclkb clkb 0 pulse(1.8 0 0 1n 1n 499n 1u)
Ep p 0 x 0 1
Bn n 0 V=1.30-v(x)
Xpos out clk p 0 nf
Xneg out clkb n 0 nf
Rout out 0 10k
.tran 1n 2u 0 1n
.end
