two coupled conductors with series resistance only
V1 in 0 PULSE(0 1 1n 0.5n 0.5n 6n 200n)
Rs0 in a0 30
Rs1 a1 0 40
Rl0 b0 0 120
Rl1 b1 0 95
W1 N=2 a0 a1 0 b0 b1 0 RLGCMODEL=wm L=1.2
.model wm W MODELTYPE=RLGC N=2 Lo=280n 40n 320n Co=110p -10p 130p Ro=6 0.5 9
.tran 0.1n 24n
.end
