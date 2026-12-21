One-bit ADC with a smooth decision around midscale and finite output drive
Vin in 0 PWL(0 0.3 5n 1.5 10n 0.3)
Vref ref 0 0.9
Bcmp raw 0 V=0.9*(1+tanh(80*(V(in)-V(ref))))
Rout raw bit 1k
Cout bit 0 100f
.tran 200p 10n 0 10p
.end
