* Temperature-sensitive supply leakage and buffer delay
r1 vdd 0 100k tc1=0.01
.model rm r tc2=0.0001
r2 vdd 0 rm 100k
r3 vdd 0 'temper*1000'
b1 vdd 0 i='1e-6*temper'
ca a 0 1f
ebuf x 0 a 0 1
ro x y 2k tc1=0.005
.end
