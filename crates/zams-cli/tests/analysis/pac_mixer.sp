Multiplication by sin(2*pi*t) followed by an RC low-pass.
Vlo lo 0 SIN(0 1 1)
Vin in 0 0.3 AC 1
Bmix mix 0 V=v(in)*v(lo)
Rout mix out 1
Cout out 0 0.05
.tran 0.001953125 1
.end
