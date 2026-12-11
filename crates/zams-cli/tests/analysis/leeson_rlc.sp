Isochronous parallel RLC, 200 pF, 50 nH, 0.7 V peak
* In coordinates (v, sqrt(L/C)*i), both restoring terms are radial.
* Rloss and Rtrim have 4 kohm parallel resistance. Gcancel cancels their loss.
Rloss tank 0 6k
Rtrim tank 0 12k
Gcancel tank 0 tank 0 -250u
C1 tank 0 200p
L1 tank fb 50n
Vsense fb drive 0
Brestore drive 0 V=3.16227766016838*i(Vsense)*((v(tank)^2+250*i(Vsense)^2)/0.49-1)
Blimit tank 0 I=0.0126491106406735*v(tank)*((v(tank)^2+250*i(Vsense)^2)/0.49-1)
Ikick 0 tank PWL(0 0 10p 0 20p 100m 1n 100m 1.01n 0)
* A large but voltage-clamped noise source has zero phase transfer.
Rdecoy quiet 0 1
Vclamp quiet 0 0
.tran 200p 400n
.end
