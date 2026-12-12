Small SIN voltage and current with DC offsets and independent nonlinear load
V1 src 0 SIN(1 1e-17 1meg)
I1 0 load SIN(1m 2e-20 1meg 0 0 90)
R1 load 0 1k
B1 out 0 V=v(src)+v(load)
D1 nonlinear 0 1e-14 0.026
R2 nonlinear 0 1k
.hb 1meg 1
.end
