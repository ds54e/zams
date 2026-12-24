* diode flicker square chopper
Iin 0 x dc 100u ac 1
D1 x 0 dm
.model dm d(is=1e-15 kf=1e-12 af=1)
Vclk clk 0 pulse(-1 1 0 1n 1n 499n 1u)
Bout out 0 v=v(x)*v(clk)
Rout out 0 10k
.tran 1n 2u 0 1n
.end
