1 MHz quadrature oscillator
N1 x y m
RX x 0 1k
RY y 0 1k
.model m quad
.tran 1n 1u 0 1n uic
.meas tran x FIND v(x) AT=1u
.end
