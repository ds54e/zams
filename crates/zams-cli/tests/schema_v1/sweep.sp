Stepped divider with a digital drive
.step param load list 100 300
Vref ref 0 1
Rbias ref out 100
Rload out 0 {load}
.tran 1p 2p
.meas tran vmax max v(out)
.end
